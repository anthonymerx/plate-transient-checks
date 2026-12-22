"""Study 1, secondary item 5 and the calibration of the published tests."""
import numpy as np
import pandas as pd
from scipy import stats

from plates import ROOT, daily_file
from study1 import basis, prepared, sweep

RES = ROOT / "results"


def nb_glm(y, x, tol=1e-10):
    """Negative binomial regression, log link, dispersion fixed at 1 (the SPSS default
    that reproduces the published standard error). Returns slope, SE, p."""
    X = np.column_stack([np.ones(len(y)), x])
    beta = np.array([np.log(y.mean()), 0.0])
    for _ in range(100):
        mu = np.exp(np.clip(X @ beta, -30, 30))
        W = mu / (1 + mu)
        H = X.T @ (W[:, None] * X)
        step = np.linalg.solve(H, X.T @ ((y - mu) / (1 + mu)))
        beta = beta + step
        if np.abs(step).max() < tol:
            break
    se = np.sqrt(np.linalg.inv(H)[1, 1])
    return beta[1], se, 2 * stats.norm.sf(abs(beta[1] / se))


def nb_estimated(y, x):
    """Same mean model with the dispersion estimated by maximum likelihood."""
    import statsmodels.api as sm
    m = sm.NegativeBinomial(y, sm.add_constant(x), loglike_method="nb2").fit(disp=0, maxiter=200)
    return m.params[1], m.bse[1], m.pvalues[1], m.params[2]


def partial_spearman(y, x, cov, group=None):
    """Spearman correlation after sweeping ranks of covariates (and group means) from both ranks."""
    r = stats.rankdata
    g = np.zeros(len(y)) if group is None else group
    Q = basis([r(c) for c in cov], g)
    a, b = sweep(r(y), Q), sweep(r(x), Q)
    rho = (a @ b) / np.sqrt((a @ a) * (b @ b))
    df = len(y) - Q.shape[1] - 1
    return rho, 2 * stats.t.sf(abs(rho) * np.sqrt(df / (1 - rho**2)), df), len(y)


def reproduce(d):
    pos = d[d["T"] > 0]
    rho, p = stats.spearmanr(pos["T"], pos.ufo)
    rows = [("Spearman, dates with a transient", "rho 0.138, p 0.015, n 310", f"rho {rho:.3f}, p {p:.3f}, n {len(pos)}")]
    b, se, p = nb_glm(d["T"].values, d.ufo.values)
    rows.append(("Negative binomial, all days, dispersion fixed at 1", "beta 0.081, SE 0.006, p < 0.001",
                 f"beta {b:.3f}, SE {se:.3f}, p {p:.1e}"))
    b, se, p, a = nb_estimated(d["T"].values, d.ufo.values.astype(float))
    rows.append(("Same model, dispersion estimated", "not reported", f"beta {b:.3f}, SE {se:.3f}, p {p:.3f}, dispersion {a:.1f}"))
    combo = (d.ufo > 0).astype(int).values + d.window.values
    b, se, p = nb_glm(d["T"].values, combo.astype(float))
    rows.append(("Combined nuclear and report score", "beta 1.073, SE 0.0834, p < 0.001", f"beta {b:.3f}, SE {se:.4f}, p {p:.1e}"))
    b, se, p, a = nb_estimated(d["T"].values, combo.astype(float))
    rows.append(("Same score, dispersion estimated", "not reported", f"beta {b:.3f}, SE {se:.3f}, p {p:.3f}, dispersion {a:.1f}"))
    return pd.DataFrame(rows, columns=["statistic", "published", "recomputed"])


def ladder():
    plates, nights, ufo = prepared()
    u = nights[nights.ufo.notna()]
    p = plates.copy()
    p["day"] = pd.to_datetime(p.listed_date)
    old = p.groupby("day").agg(total=("n", "sum"))
    old["ufo"] = ufo.reindex(old.index)
    old = old.dropna()
    year = u.index.year.values
    rows = [("published date labels", *partial_spearman(old.total, old.ufo, [])),
            ("corrected evening dates", *partial_spearman(u.total, u.ufo, [])),
            ("+ number of plates", *partial_spearman(u.total, u.ufo, [u.plates])),
            ("+ Galactic latitude of the fields", *partial_spearman(u.total, u.ufo, [u.plates, u.sinb])),
            ("+ calendar year", *partial_spearman(u.total, u.ufo, [u.plates, u.sinb], year)),
            ("+ observing run (lunation) in place of year",
             *partial_spearman(u.total, u.ufo, [u.plates, u.sinb], u.lunation.values))]
    return pd.DataFrame(rows, columns=["step", "rho", "nominal_p", "nights"])


def calibration(d, lo=45):
    """Slide the report series by every offset. Any real same-day link is destroyed."""
    T, U = d["T"].values, d.ufo.values.astype(float)
    pos = T > 0
    rt = stats.rankdata(T[pos])
    rt = (rt - rt.mean()) / rt.std()
    n = pos.sum()
    rows = []
    for k in range(lo, len(T) - lo + 1):
        s = np.roll(U, k)
        ru = stats.rankdata(s[pos])
        rho = (rt * (ru - ru.mean())).mean() / ru.std()
        ps = 2 * stats.t.sf(abs(rho) * np.sqrt((n - 2) / (1 - rho**2)), n - 2)
        b, se, pg = nb_glm(T, s)
        rows.append((k, rho, ps, b, se, pg))
    return pd.DataFrame(rows, columns=["offset_days", "rho", "p_spearman", "nb_beta", "nb_se", "p_nb"])


if __name__ == "__main__":
    d = daily_file()
    rep = reproduce(d)
    rep.to_csv(RES / "ufo_published_statistics.csv", index=False, lineterminator="\n")
    print(rep.to_string())
    lad = ladder()
    lad.round(4).to_csv(RES / "ufo_adjustment_steps.csv", index=False, lineterminator="\n")
    print(lad.round(4).to_string())
    cal = calibration(d)
    cal.to_csv(RES / "ufo_shifted_series.csv", index=False, lineterminator="\n", float_format="%.6g")
    rho0 = stats.spearmanr(d["T"][d["T"] > 0], d.ufo[d["T"] > 0])[0]
    b0 = nb_glm(d["T"].values, d.ufo.values)[0]
    summary = pd.DataFrame([
        ("offsets tried", len(cal)),
        ("Spearman p < 0.05, share of offsets", (cal.p_spearman < .05).mean()),
        ("Spearman rho at least as large as observed (one-sided)", (cal.rho >= rho0).mean()),
        ("Spearman |rho| at least as large as observed", (cal.rho.abs() >= abs(rho0)).mean()),
        ("negative binomial p < 0.05, share of offsets", (cal.p_nb < .05).mean()),
        ("negative binomial p < 0.001, share of offsets", (cal.p_nb < .001).mean()),
        ("negative binomial beta at least as large as observed (one-sided)", (cal.nb_beta >= b0).mean()),
        ("negative binomial |beta| at least as large as observed", (cal.nb_beta.abs() >= abs(b0)).mean()),
    ], columns=["quantity", "value"])
    summary.round(4).to_csv(RES / "ufo_calibration.csv", index=False, lineterminator="\n")
    print(summary.round(4).to_string())
