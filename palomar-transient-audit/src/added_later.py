"""Checks added after the planned analyses had been run. None of them was in PROTOCOL.md."""
import numpy as np
import pandas as pd
from scipy import stats

from plates import END, ROOT, START, build, daily_file
from study1 import fit, prepared
from study3 import kp_daily, moon_age, trend, BINS

RES = ROOT / "results"


def fake_storms(T, days, plates_per_day, rng, draws=20_000):
    """Six random 'storm' dates at least 26 days apart, scored like the real six."""
    n = len(days)
    out = []
    while len(out) < draws:
        s = np.sort(rng.integers(-45, n, 6))
        if np.diff(s).min() < 26:
            continue
        rec, near = np.zeros(n, bool), np.zeros(n, bool)
        for a in s:
            rec[max(0, a + 25):max(0, a + 46)] = True
            near[max(0, a - 50):max(0, a + 51)] = True
        if rec.sum() < 60:
            continue
        a, b = T[rec], T[~near]
        out.append((a.mean() / b.mean(), stats.mannwhitneyu(a, b, alternative="greater")[1]))
    return np.array(out)


def main():
    rng = np.random.default_rng(19520719)
    d = daily_file()
    days, T = d.index, d["T"].values.astype(float)
    rows = []
    fake = fake_storms(T, days, None, rng)
    rows += [("recovery ratio, six random dates", "share with ratio at least 3.09", (fake[:, 0] >= 3.0895).mean()),
             ("recovery ratio, six random dates", "share with rank-sum p at most 0.00066", (fake[:, 1] <= .00066).mean()),
             ("recovery ratio, six random dates", "share with rank-sum p < 0.05", (fake[:, 1] < .05).mean())]

    kp = kp_daily()
    peak = pd.concat([kp.shift(i) for i in range(3)], axis=1).max(axis=1).reindex(days).values
    hit = T > 0
    keep = np.isin((moon_age(days) * 8).astype(int), [j for j in range(8) if hit[(moon_age(days) * 8).astype(int) == j].mean() >= .02])
    zs = []
    for k in range(45, len(days) - 44):
        x = np.roll(peak, k)
        n = [((x >= lo) & (x < hi) & keep).sum() for lo, hi, _ in BINS]
        c = [((x >= lo) & (x < hi) & keep & hit).sum() for lo, hi, _ in BINS]
        zs.append(trend(n, c)[0])
    zs = np.array(zs)
    z0 = trend([((peak >= lo) & (peak < hi) & keep).sum() for lo, hi, _ in BINS],
               [((peak >= lo) & (peak < hi) & keep & hit).sum() for lo, hi, _ in BINS])[0]
    rows += [("Kp dose-response, shifted Kp series", "observed Z", z0),
             ("Kp dose-response, shifted Kp series", "share with |Z| > 1.96", (np.abs(zs) > 1.96).mean()),
             ("Kp dose-response, shifted Kp series", "share with |Z| at least as large as observed", (np.abs(zs) >= abs(z0)).mean())]

    plates, nights, ufo = prepared()
    use = nights[nights.ufo.notna()]
    prof = []
    for lag in range(-180, 181):
        x = ufo.reindex(use.index + pd.Timedelta(days=lag))
        ok = x.notna().values
        prof.append((lag, *stats.spearmanr(use.total.values[ok], x.values[ok]), ok.sum()))
    prof = pd.DataFrame(prof, columns=["report_date_minus_evening", "rho", "nominal_p", "nights"])
    prof.round(4).to_csv(RES / "ufo_lag_profile.csv", index=False, lineterminator="\n")
    r0 = prof.rho[prof.report_date_minus_evening == 0].iloc[0]
    near = prof[prof.report_date_minus_evening.abs().between(1, 30)]
    rows += [("reports on corrected evenings", "Spearman rho, same date", r0),
             ("reports on corrected evenings", "mean rho at offsets of 1 to 30 days", near.rho.mean()),
             ("reports on corrected evenings", "largest rho at offsets of 1 to 30 days", near.rho.max()),
             ("reports on corrected evenings", "share of offsets of 1 to 30 days with rho at least as large", (near.rho >= r0).mean())]
    full = []
    values = ufo.values.astype(float)
    pos = ufo.index.get_indexer(use.index)
    for k in range(45, len(values) - 44):
        full.append(stats.spearmanr(use.total.values, np.roll(values, k)[pos])[0])
    full = np.array(full)
    rows += [("reports on corrected evenings, shifted series", "share with |rho| at least as large", (np.abs(full) >= r0).mean()),
             ("reports on corrected evenings, shifted series", "share with rho at least as large", (full >= r0).mean())]
    out = pd.DataFrame(rows, columns=["check", "quantity", "value"])
    out.round(4).to_csv(RES / "added_later_calibration.csv", index=False, lineterminator="\n")
    print(out.round(4).to_string())

    # The Study 1 design applied to the nuclear window, on UT dates.
    w = d.window.reindex(nights.index + pd.Timedelta(days=1))
    ok = w.notna().values
    n = nights[ok]
    cov = [np.log(n.plates.values), n.sinb.values]
    r = [dict(test="nuclear window (UT dates), within lunation", **fit(np.log(n.total.values), w.values[ok].astype(float), cov, n.lunation.values))]
    peak_s = pd.concat([kp.shift(i) for i in range(3)], axis=1).max(axis=1)
    r = pd.DataFrame(r)
    r.round(4).to_csv(RES / "nuclear_within_lunation.csv", index=False, lineterminator="\n")
    print(r.round(4).to_string())

    # Storm recovery window: what is left after the number of plates is taken into account.
    storm_days = kp.index[kp >= 5]
    iso = [s for s in storm_days if not (kp[s - pd.Timedelta(days=25):s - pd.Timedelta(days=1)] >= 5).any()]
    iso = [s for s in iso if pd.Timestamp(START) - pd.Timedelta(days=45) <= s <= pd.Timestamp(END)]
    lag = np.array([[(x - s).days for s in iso] for x in days])
    rec, quiet = ((lag >= 25) & (lag <= 45)).any(1), ~(np.abs(lag) <= 50).any(1)
    npl = pd.Series(1, index=pd.to_datetime(plates.listed_date)).groupby(level=0).sum().reindex(days).fillna(0).values
    per = pd.DataFrame([(name, int((npl[m] > 0).sum()), int(npl[m].sum()), T[m].sum() / npl[m].sum(),
                         np.median((T[m] / np.maximum(npl[m], 1))[npl[m] > 0])) for name, m in (("recovery, days 25-45", rec), ("quiet", quiet))],
                       columns=["period", "nights_with_plates", "plates", "transients_per_plate", "median_night_per_plate"])
    per.round(1).to_csv(RES / "storm_recovery_per_plate.csv", index=False, lineterminator="\n")
    print(per.round(1).to_string())

    # The two July 1952 plates often set beside the Washington radar episodes.
    s = plates[plates.label.isin(["E533", "E542"])][["region", "label", "listed_date", "ut_hour", "evening", "pst", "n"]].copy()
    s["percentile_of_plate_counts"] = [round(100 * (plates.n < v).mean(), 1) for v in s.n]
    s["start_utc"] = [str(pd.Timestamp(e) + pd.Timedelta(hours=8 + h))[:16] for e, h in zip(s.evening, s.pst)]
    s["start_eastern_daylight"] = [str(pd.Timestamp(e) + pd.Timedelta(hours=4 + h))[:16] for e, h in zip(s.evening, s.pst)]
    s.loc[s.pst < 12, ["start_utc"]] = [str(pd.Timestamp(e) + pd.Timedelta(hours=24 + 8 + h))[:16] for e, h in zip(s.evening[s.pst < 12], s.pst[s.pst < 12])]
    s.loc[s.pst < 12, ["start_eastern_daylight"]] = [str(pd.Timestamp(e) + pd.Timedelta(hours=24 + 4 + h))[:16] for e, h in zip(s.evening[s.pst < 12], s.pst[s.pst < 12])]
    s.to_csv(RES / "july_1952_plates.csv", index=False, lineterminator="\n")
    print(s.to_string())


if __name__ == "__main__":
    main()
