"""Study 1. Do nights with more UFO reports have more catalogued transients?

Follows PROTOCOL.md. Report counts are daily UFOCAT totals from the public daily file.
"""
import numpy as np
import pandas as pd
from scipy import stats

from plates import ROOT, catalogue_nights, daily_file

SEED = 19520719
NPERM = 100_000
RES = ROOT / "results"


def basis(cov, group):
    """Orthonormal basis of lunation indicators plus covariates."""
    dummies = (group[:, None] == np.unique(group)[None, :]).astype(float)
    X = np.column_stack([dummies] + [c[:, None] for c in cov])
    u, s, _ = np.linalg.svd(X, full_matrices=False)
    return u[:, s > 1e-10 * s[0]]


def sweep(v, Q):
    return v - (v @ Q) @ Q.T


def shuffle_within(x, group, n, rng):
    """n copies of x with values shuffled inside each group."""
    order = np.argsort(group, kind="stable")
    code = np.searchsorted(np.unique(group), group)[order]
    keys = rng.random((n, len(x))) + code
    out = np.empty((n, len(x)))
    out[:, order] = x[order][np.argsort(keys, axis=1)]
    return out


def fit(y, x, cov, group, nperm=NPERM, seed=SEED):
    """Within-lunation slope, permutation p, run-clustered interval, detectable effect."""
    Q = basis(cov, group)
    ry, rx = sweep(y, Q), sweep(x, Q)
    sxx = rx @ rx
    b = rx @ ry / sxx
    e = ry - b * rx
    codes = np.unique(group, return_inverse=True)[1]
    score = np.bincount(codes, rx * e)
    G, n, k = len(score), len(y), Q.shape[1] + 1
    se = np.sqrt((score**2).sum() * G / (G - 1) * (n - 1) / (n - k)) / sxx
    half = stats.t.ppf(.975, G - 1) * se
    rng = np.random.default_rng(seed)
    null = []
    for start in range(0, nperm, 5000):
        xs = sweep(shuffle_within(x, group, min(5000, nperm - start), rng), Q)
        null.append(xs @ ry / (xs**2).sum(1))
    null = np.concatenate(null)
    p = (1 + (np.abs(null) >= abs(b) - 1e-12).sum()) / (nperm + 1)
    # Smallest slope detected 80% of the time: shift the null until 80% passes the 5% cut.
    cut = np.quantile(np.abs(null), .95)
    lo, hi = 0.0, 20 * null.std()
    for _ in range(60):
        mid = (lo + hi) / 2
        power = (np.abs(null + mid) >= cut).mean()
        lo, hi = (mid, hi) if power < .8 else (lo, mid)
    informative = sum(np.ptp(x[codes == g]) > 0 for g in range(G))
    return dict(nights=n, lunations=G, informative_lunations=informative, slope=b, se_clustered=se,
                ci_low=b - half, ci_high=b + half, p_perm=p, detectable_80=hi)


def prepared():
    plates, nights = catalogue_nights()
    ufo = daily_file().ufo
    nights["ufo"] = ufo.reindex(nights.index)
    return plates, nights, ufo


def run():
    plates, nights, ufo = prepared()
    use = nights[nights.ufo.notna()]
    print(len(nights), "catalogue nights;", len(use), "inside the report file")
    y = np.log(use.total.values)
    group = use.lunation.values
    cov = [np.log(use.plates.values), use.sinb.values]
    log1 = np.log1p(use.ufo.values)
    rows = [dict(test="PRIMARY log(1+reports), same evening", **fit(y, log1, cov, group))]
    rows.append(dict(test="raw report count, same evening", **fit(y, use.ufo.values.astype(float), cov, group)))
    rows.append(dict(test="any report, same evening", **fit(y, (use.ufo.values > 0).astype(float), cov, group)))
    for lag in range(-3, 4):
        if lag:
            x = ufo.reindex(use.index + pd.Timedelta(days=lag))
            ok = x.notna().values
            rows.append(dict(test=f"log(1+reports), report date = evening {lag:+d} d",
                             **fit(y[ok], np.log1p(x.values[ok]), [c[ok] for c in cov], group[ok], 20_000)))
    # The published labels mix evening and UT dates: 159 plates carry evening + 1.
    p = plates.copy()
    p["day"] = pd.to_datetime(p.listed_date)
    pub = p.groupby("day").agg(total=("n", "sum"), plates=("n", "size"), sinb=("sinb", "mean"))
    jd = pub.index.map(pd.Timestamp.to_julian_date).values + 0.5
    pub["lunation"] = np.floor((jd - 2451550.1) / 29.530588853 + 0.5).astype(int)
    pub["ufo"] = ufo.reindex(pub.index)
    pub = pub[pub.ufo.notna()]
    rows.append(dict(test="log(1+reports), published date labels",
                     **fit(np.log(pub.total.values), np.log1p(pub.ufo.values),
                           [np.log(pub.plates.values), pub.sinb.values], pub.lunation.values, 20_000)))
    for col, name in (("center", "within 2 deg of plate centre"), ("prob50", "score at least 0.5")):
        rows.append(dict(test=f"log(1+reports), transients {name} (log(1+n))",
                         **fit(np.log1p(use[col].values), log1, cov, group, 20_000)))
    for year in range(1949, 1958):
        keep = use.index.year != year
        rows.append(dict(test=f"log(1+reports), without {year}",
                         **fit(y[keep], log1[keep], [c[keep] for c in cov], group[keep], 20_000)))
    out = pd.DataFrame(rows)
    out.round(4).to_csv(RES / "ufo_within_lunation.csv", index=False, lineterminator="\n")
    nights.round(4).to_csv(RES / "nights.csv", lineterminator="\n")
    print(out.round(4).to_string())


if __name__ == "__main__":
    run()
