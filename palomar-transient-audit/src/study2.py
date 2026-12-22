"""Study 2. The reply's test on 370 observing nights (arXiv 2602.15171, p. 5)."""
import numpy as np
import pandas as pd
from scipy import stats

from plates import END, ONE, RAW, ROOT, START, build, catalogue_nights, daily_file

RES = ROOT / "results"


def two_by_two(name, dates, hit, window, note=""):
    dates = pd.DatetimeIndex(sorted(dates))
    w = window.reindex(dates).values.astype(bool)
    h = np.isin(dates, hit)
    a, b, c, d = (h & w).sum(), (~h & w).sum(), (h & ~w).sum(), (~h & ~w).sum()
    p = stats.fisher_exact([[a, b], [c, d]], alternative="greater")[1]
    return dict(comparison=name, nights=len(dates), in_window=a + b, in_window_with_transient=a,
                pct_in=round(100 * a / (a + b), 1), outside=c + d, outside_with_transient=c,
                pct_out=round(100 * c / (c + d), 1), one_tailed_p=round(p, 4), note=note)


def main():
    d = daily_file()
    window = d.window.astype(bool)
    published_hit = d.index[d["T"] > 0]
    strict = pd.DatetimeIndex(pd.read_csv(RAW / "doherty_poss_i_observing_dates_strict.csv", parse_dates=["obs_date"]).obs_date)
    plates, nights = catalogue_nights()
    allp = build()
    allp = allp[allp.evening.notna()]
    lo, hi = pd.Timestamp(START), pd.Timestamp(END)
    clip = lambda s: pd.DatetimeIndex([x for x in pd.to_datetime(sorted(set(s))) if lo <= x <= hi])
    evening_all, ut_all = clip(allp.evening), clip([e + ONE for e in allp.evening])
    north = allp[allp.north]
    ev_hit, ut_hit = clip(nights.index), clip(nights.index + pd.Timedelta(days=1))
    log = pd.DatetimeIndex(pd.to_datetime([r.split("\t")[8] for r in (RAW / "VI_25_nposs.tsv").read_text().splitlines()
                                           if r and r[0] != "#"][3:]))
    log = log[(log >= lo) & (log <= hi)].unique()
    print("observing dates printed in the Palomar log inside the period:", len(log),
          "| identical to the public 370-date list:", set(log) == set(strict))
    rows = [two_by_two("reply as published: 72.8% outside, 84.2% inside, p 0.046", strict, published_hit, window,
                       "evening dates joined to plate-list dates")]
    lost = published_hit.difference(strict)
    rows.append(two_by_two("both sides on evening dates, all red plates", evening_all, ev_hit, window))
    rows.append(two_by_two("both sides on UT dates, all red plates", ut_all, ut_hit, window))
    rows.append(two_by_two("evening dates, nights with a plate reaching the northern sky", clip(north.evening), ev_hit, window))
    rows.append(two_by_two("UT dates, nights with a plate reaching the northern sky", clip([e + ONE for e in north.evening]), ut_hit, window))
    out = pd.DataFrame(rows)
    out.to_csv(RES / "reply_370_nights.csv", index=False, lineterminator="\n")
    print(out.drop(columns="note").to_string())
    print("dates with catalogued transients in the public file:", len(published_hit), "| absent from the 370-date list:", len(lost),
          "| transients on them:", int(d["T"].reindex(lost).sum()))
    lp = plates[plates.listed_date.map(pd.Timestamp).isin(lost)]
    print("plates on those dates:", len(lp), "| of which carry a UT date:",
          int((lp.listed_date == [e + ONE for e in lp.evening]).sum()))
    pd.DataFrame({"date": lost.strftime("%Y-%m-%d"), "transients": d["T"].reindex(lost).values.astype(int)}).to_csv(
        RES / "reply_lost_dates.csv", index=False, lineterminator="\n")
    # The counts test quoted in the reply, before and after the repair.
    def mwu(dates, total):
        w = window.reindex(dates).values
        t = total.reindex(dates).fillna(0).values
        return stats.mannwhitneyu(t[w], t[~w], alternative="greater")[1]
    ut_total = nights.total.copy(); ut_total.index = ut_total.index + pd.Timedelta(days=1)
    u = d.ufo.reindex(strict); t = d["T"].reindex(strict)
    rho = stats.spearmanr(t, u)
    counts = pd.DataFrame([
        ("reply as published (p 0.046)", len(strict), mwu(strict, d["T"])),
        ("UT dates, nights with catalogued plates", len(ut_hit), mwu(ut_hit, ut_total)),
        ("evening dates, nights with catalogued plates", len(ev_hit), mwu(ev_hit, nights.total)),
    ], columns=["counts, Mann-Whitney one-tailed", "nights", "p"])
    counts.round(4).to_csv(RES / "reply_counts.csv", index=False, lineterminator="\n")
    print(counts.round(4).to_string())
    print("reply's report correlation on 370 dates: rho %.3f p %.3f (published 0.13, 0.011)" % rho)


if __name__ == "__main__":
    main()
