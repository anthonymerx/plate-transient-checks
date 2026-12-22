"""Static figures for the note. Every plotted value is read from results/."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from plates import ROOT

RES, FIG = ROOT / "results", ROOT / "figures"
BLUE, ORANGE, INK, SOFT, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": INK, "axes.labelcolor": SOFT,
                     "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": GRID, "figure.facecolor": "white"})


def frame(w=8.4, h=4.4):
    fig, ax = plt.subplots(figsize=(w, h), dpi=200)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    ax.set_axisbelow(True)
    return fig, ax


def head(fig, title, sub):
    fig.text(.02, .965, title, fontsize=13.5, weight="bold", va="top")
    fig.text(.02, .895, sub, fontsize=10, color=SOFT, va="top")


def storm():
    t = pd.read_csv(RES / "storm_dose_response.csv").set_index("outcome")
    bins = list(t.columns[:5])
    get = lambda row: np.array([float(v.split("= ")[1].rstrip("%")) for v in t.loc[row, bins]])
    fig, ax = frame()
    x = np.arange(5)
    for row, colour, label, dx in (("transient on the date", BLUE, "dates with a catalogued transient", -.07),
                                   ("northern plate in the log, listed dates", ORANGE, "dates with a northern plate, no transient data used", .07)):
        ax.plot(x + dx, get(row), color=colour, lw=2, marker="o", ms=8, mec="white", mew=1.6, label=label)
    ax.set_xticks(x, [b.replace(", ", "\n") for b in bins])
    ax.set_ylim(0, 20)
    ax.set_yticks([0, 5, 10, 15, 20], ["0%", "5%", "10%", "15%", "20%"])
    ax.grid(axis="y", color=GRID, lw=.8)
    ax.set_xlabel("Highest Kp on the date or the two days before")
    ax.legend(frameon=False, loc="lower left", fontsize=10)
    head(fig, "The storm effect is already in the telescope's log",
         "Share of 2,039 dates, by geomagnetic activity. Same dates and Moon-phase filter as the published analysis.")
    fig.subplots_adjust(top=.8, bottom=.2, left=.08, right=.98)
    fig.savefig(FIG / "storm.png")


def lags():
    t = pd.read_csv(RES / "ufo_within_lunation.csv")
    rows = {0: t[t.test.str.startswith("PRIMARY")].iloc[0]}
    for k in (-3, -2, -1, 1, 2, 3):
        rows[k] = t[t.test == f"log(1+reports), report date = evening {k:+d} d"].iloc[0]
    fig, ax = frame()
    k = np.array(sorted(rows))
    s = np.array([rows[i].slope for i in k])
    lo, hi = (np.array([rows[i][c] for i in k]) for c in ("ci_low", "ci_high"))
    ax.axhline(0, color=SOFT, lw=1.5, dashes=(6, 4))
    ax.vlines(k, lo, hi, color=BLUE, lw=2)
    ax.plot(k, s, "o", ms=9, color=BLUE, mec="white", mew=1.6)
    ax.set_xticks(k, ["3 days\nbefore", "2 before", "1 before", "same\nevening", "1 after", "2 after", "3 days\nafter"])
    ax.set_xlabel("Date of the UFO reports relative to the evening of the plates")
    ax.set_ylabel("Slope (log transients per\nlog of 1 + reports)")
    ax.grid(axis="y", color=GRID, lw=.8)
    r = rows[0]
    ax.annotate(f"planned test: {r.slope:.2f}\np = {r.p_perm:.3f}", (0, r.ci_high), xytext=(.18, r.ci_high - .015), fontsize=10, va="top")
    head(fig, "UFO reports and transients within the same observing run",
         f"{int(r.nights)} nights in {int(r.lunations)} lunations, 1949 to 1957. Bars are 95% intervals. No link at the dashed line.")
    fig.subplots_adjust(top=.8, bottom=.22, left=.13, right=.98)
    fig.savefig(FIG / "ufo_lags.png")


def calibration():
    c = pd.read_csv(RES / "ufo_shifted_series.csv")
    items = [("Published regression, p < 0.001", (c.p_nb < .001).mean(), .001),
             ("Published regression, p < 0.05", (c.p_nb < .05).mean(), .05),
             ("Published correlation, p < 0.05", (c.p_spearman < .05).mean(), .05)]
    fig, ax = frame(8.4, 3.5)
    y = np.arange(3)[::-1]
    ax.barh(y, [100 * v for _, v, _ in items], height=.34, color=BLUE)
    for yy, (_, v, nominal) in zip(y, items):
        ax.text(100 * v + 1.2, yy, f"{100*v:.0f}%", va="center", fontsize=11)
        ax.text(0, yy - .33, f"a sound test: {100*nominal:g}%", va="center", fontsize=9, color=SOFT)
    ax.set_yticks(y, [i[0] for i in items], color=INK)
    ax.set_xlim(0, 100)
    ax.set_ylim(-.62, 2.4)
    ax.set_xticks([0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%"])
    ax.grid(axis="x", color=GRID, lw=.8)
    ax.spines["left"].set_visible(False)
    head(fig, "How often the published tests find a link that cannot be there",
         f"Share of {len(c):,} artificial data sets in which the UFO report series was slid by 45 or more days.")
    fig.subplots_adjust(top=.76, bottom=.12, left=.33, right=.95)
    fig.savefig(FIG / "calibration.png")


if __name__ == "__main__":
    storm(); lags(); calibration()
