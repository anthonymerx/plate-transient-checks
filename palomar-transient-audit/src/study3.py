"""Study 3. The geomagnetic storm results, with and without any transient data."""
import numpy as np
import pandas as pd
from scipy import stats

from plates import END, RAW, ROOT, START, build, catalogue_nights, daily_file
from study1 import fit

RES = ROOT / "results"
BINS = [(-1, 5, "Quiet, Kp < 5"), (5, 6, "Kp 5"), (6, 7, "Kp 6"), (7, 8, "Kp 7"), (8, 10, "Kp 8-9")]
PUBLISHED = {"Quiet, Kp < 5": (1170, 203), "Kp 5": (456, 53), "Kp 6": (259, 38), "Kp 7": (113, 13), "Kp 8-9": (41, 1)}


def kp_daily():
    rows = [l.split() for l in (RAW / "Kp_ap_Ap_SN_F107_since_1932.txt").read_text().splitlines() if l and l[0] != "#"]
    idx = pd.to_datetime(["-".join(r[:3]) for r in rows])
    s = pd.Series([max(float(v) for v in r[7:15]) for r in rows], index=idx)
    return s["1949-06-01":"1958-12-31"]


def moon_age(index):
    jd = index.map(pd.Timestamp.to_julian_date).values + 0.5
    return ((jd - 2451550.1) / 29.530588853) % 1


def trend(n, k, scores=np.arange(5)):
    """Cochran-Armitage trend test, Z and two-sided p."""
    n, k = np.asarray(n, float), np.asarray(k, float)
    N, p = n.sum(), k.sum() / n.sum()
    t = (scores * (k - n * p)).sum()
    v = p * (1 - p) * ((scores**2 * n).sum() - (scores * n).sum()**2 / N)
    z = t / np.sqrt(v)
    return z, 2 * stats.norm.sf(abs(z))


def dose(hit, x, keep):
    n = [int(((x >= lo) & (x < hi) & keep).sum()) for lo, hi, _ in BINS]
    k = [int(((x >= lo) & (x < hi) & keep & hit).sum()) for lo, hi, _ in BINS]
    return n, k


def main():
    d = daily_file()
    kp = kp_daily()
    days = d.index
    # Highest Kp on the day or the two days before, as in arXiv 2604.04950.
    peak = pd.concat([kp.shift(i) for i in range(3)], axis=1).max(axis=1).reindex(days).values
    hit = (d["T"] > 0).values
    allp = build()
    north = allp[allp.north & allp.evening.notna()]
    listed = np.isin(days, pd.to_datetime(north.listed_date.unique()))      # the dates the literature uses
    ut = np.isin(days, pd.to_datetime([e + pd.Timedelta(days=1).to_pytimedelta() for e in north.evening.unique()]))
    age = moon_age(days)
    # Drop Moon-phase bins with a transient rate below 2%, as the paper describes. The bin count is not
    # stated there. Keep the choice whose retained total is closest to the published 2,039 days.
    best = None
    for nb in range(6, 41):
        for off in np.arange(0, 1, .25):
            b = ((age * nb + off) % nb).astype(int)
            rate = np.array([hit[b == j].mean() for j in range(nb)])
            keep = rate[b] >= .02
            if best is None or abs(keep.sum() - 2039) < abs(best[0].sum() - 2039):
                best = (keep, nb, off)
    keep, nb, off = best
    print("Moon bins used:", nb, "days kept:", keep.sum(), "(published 2,039)")
    rows = []
    for name, y in (("transient on the date", hit), ("northern plate in the log, listed dates", listed),
                    ("northern plate in the log, UT dates", ut)):
        n, k = dose(y, peak, keep)
        z, p = trend(n, k)
        rows.append(dict(outcome=name, **{lab: f"{kk}/{nn} = {100*kk/nn:.1f}%" for (_, _, lab), nn, kk in zip(BINS, n, k)},
                         trend_z=round(z, 2), p=round(p, 4)))
    pub = PUBLISHED.values()
    z, p = trend([v[0] for v in pub], [v[1] for v in pub])
    rows.insert(0, dict(outcome="published (arXiv 2604.04950, Table 1)", **{k: f"{b}/{a} = {100*b/a:.1f}%" for k, (a, b) in PUBLISHED.items()},
                        trend_z=round(z, 2), p=round(p, 4)))
    n, k = dose(hit, peak, listed)
    rows.append(dict(outcome="transient, given a northern plate, listed dates",
                     **{lab: f"{kk}/{nn} = {100*kk/nn:.1f}%" for (_, _, lab), nn, kk in zip(BINS, n, k)},
                     trend_z=round(trend(n, k)[0], 2), p=round(trend(n, k)[1], 4)))
    out = pd.DataFrame(rows)
    out.to_csv(RES / "storm_dose_response.csv", index=False, lineterminator="\n")
    print(out.to_string())

    # Counts on observed nights. Kp for the UT date of the plates and the two days before.
    plates, nights = catalogue_nights()
    utd = nights.index + pd.Timedelta(days=1)
    x = pd.concat([kp.shift(i) for i in range(3)], axis=1).max(axis=1).reindex(utd).values
    cov = [np.log(nights.plates.values), nights.sinb.values]
    r = [dict(test="log transients on peak Kp (0-2 days before), within lunation",
              **fit(np.log(nights.total.values), x, cov, nights.lunation.values)),
         dict(test="log transients on storm indicator (peak Kp >= 5), within lunation",
              **fit(np.log(nights.total.values), (x >= 5).astype(float), cov, nights.lunation.values))]
    r = pd.DataFrame(r)
    r.round(4).to_csv(RES / "storm_within_lunation.csv", index=False, lineterminator="\n")
    print(r.round(4).to_string())

    # Recovery profile, arXiv 2604.06234. Isolated storms: no other Kp >= 5 day in the 25 days before.
    storm = kp >= 5
    sd = kp.index[storm]
    recs = []
    for iso_name, isolated in (("no storm in the previous 25 days", [s for s in sd if not storm[s - pd.Timedelta(days=25):s - pd.Timedelta(days=1)].any()]),
                               ("no storm within 25 days either side", [s for s in sd if not storm[s - pd.Timedelta(days=25):s - pd.Timedelta(days=1)].any()
                                                                       and not storm[s + pd.Timedelta(days=1):s + pd.Timedelta(days=25)].any()])):
        iso = [s for s in isolated if pd.Timestamp(START) - pd.Timedelta(days=45) <= s <= pd.Timestamp(END)]
        rec = np.zeros(len(days), bool)
        near = np.zeros(len(days), bool)
        for s in iso:
            lag = (days - s).days.values
            rec |= (lag >= 25) & (lag <= 45)
            near |= np.abs(lag) <= 50
        quiet = ~near
        for name, y in (("transients per date", d["T"].values.astype(float)), ("northern plate in the log (0/1), listed dates", listed.astype(float)),
                        ("northern plates per date, listed dates", pd.Series(1, index=pd.to_datetime(north.listed_date)).groupby(level=0).sum().reindex(days).fillna(0).values)):
            a, b = y[rec], y[quiet]
            recs.append(dict(isolation=iso_name, storms=len(iso), outcome=name, recovery_days=int(rec.sum()), quiet_days=int(quiet.sum()),
                             mean_recovery=round(a.mean(), 3), mean_quiet=round(b.mean(), 3), ratio=round(a.mean() / b.mean(), 2) if b.mean() else np.nan,
                             rank_sum_p=stats.mannwhitneyu(a, b, alternative="greater")[1]))
    recs = pd.DataFrame(recs)
    recs.round(5).to_csv(RES / "storm_recovery.csv", index=False, lineterminator="\n")
    print("published: 6 storms, 126 recovery dates, 2,150 quiet dates, means 103.2 and 33.4, ratio 3.09, p 0.00066")
    print(recs.round(5).to_string())


if __name__ == "__main__":
    main()
