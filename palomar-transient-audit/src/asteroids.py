"""Asteroid check of the disputed plate dates. Needs a network connection, so run.py skips it.

A main-belt asteroid moves far enough in two months or a year to leave the field. If the
date is right it lies at the predicted position as a short trail, and the same spot is
empty on the second-epoch survey. The method is the one used by N. Hernandez.
Positions come from SkyBoT (IMCCE). Images come from the Digitized Sky Survey (STScI).
"""
import io
import urllib.parse
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

from plates import ROOT, build

warnings.filterwarnings("ignore")
# plate label: start time from the Palomar log, start time in the Hernandez table
DATES = {"E1079": ("1954-06-01 04:48", "1954-04-01 08:48"),
         "E673": ("1953-02-14 09:14", "1955-02-14 09:14"),
         "E933": ("1954-01-01 08:43", "1953-01-01 08:43")}
PER_DATE, FAINTEST = 25, 18.6


def fetch(url, data):
    query = url + "?" + urllib.parse.urlencode(data)
    for attempt in range(4):
        try:
            request = urllib.request.Request(query, headers={"User-Agent": "Mozilla/5.0"})
            return urllib.request.urlopen(request, timeout=120).read()
        except OSError as error:
            last = error
    raise last


def predicted(plate, start):
    from astropy.time import Time
    jd = Time(start).jd + 25 / 1440          # middle of a 50-minute exposure
    text = fetch("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php",
                 {"-ep": f"{jd:.6f}", "-ra": plate.ra, "-dec": plate.dec, "-rd": 3.0, "-mime": "text",
                  "-output": "basic", "-loc": "675", "-filter": 0, "-objFilter": "100", "-refsys": "EQJ2000"}).decode()
    if text and not text.startswith("# Flag: 1"):       # a failed search arrives as an ordinary page, an empty field as an empty one
        raise ValueError("SkyBoT failed: " + text[:120])
    rows = [[c.strip() for c in s.split("|")] for s in text.splitlines() if s and s[0] != "#"]
    rows = sorted((r for r in rows if len(r) > 6 and r[5]), key=lambda r: float(r[5]))
    return [r for r in rows if float(r[5]) <= FAINTEST][:PER_DATE]


def cutout(survey, c):
    from astropy.io import fits
    raw = fetch("https://archive.stsci.edu/cgi-bin/dss_search",
                {"v": survey, "r": f"{c.ra.deg:.6f}", "d": f"{c.dec.deg:.6f}", "e": "J2000", "h": 4, "w": 4, "f": "fits", "c": "none"})
    h = fits.open(io.BytesIO(raw))[0]
    return h.data.astype(float), h.header


def peak(d):
    """Highest pixel within 8 arcsec of the prediction, in robust sky deviations."""
    ny, nx = d.shape
    y, x = np.mgrid[:ny, :nx]
    r = np.hypot(x - (nx - 1) / 2, y - (ny - 1) / 2) * 240 / nx
    sky = np.median(d)
    return float((d[r < 8].max() - sky) / (1.4826 * np.median(np.abs(d - sky))))


def main():
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    plates = build().set_index("label")
    jobs = []
    for label, starts in DATES.items():
        for source, start in zip(("Palomar log", "Hernandez table"), starts):
            for r in predicted(plates.loc[label], start):
                jobs.append((label, source, start, r[0], r[1], float(r[5]), SkyCoord(r[2] + " " + r[3], unit=(u.hourangle, u.deg))))
    with ThreadPoolExecutor(6) as pool:
        first = list(pool.map(lambda j: cutout("poss1_red", j[-1]), jobs))
        second = list(pool.map(lambda j: cutout("poss2ukstu_red", j[-1]), jobs))
    rows = []
    for j, (a, ha), (b, _) in zip(jobs, first, second):
        if ha["PLTLABEL"].strip() != j[0]:
            raise ValueError(f"Archive served plate {ha['PLTLABEL']} instead of {j[0]}")
        rows.append((*j[:6], round(j[6].ra.deg, 5), round(j[6].dec.deg, 5), round(peak(a), 1), round(peak(b), 1)))
    out = pd.DataFrame(rows, columns="plate date_from start_ut number name predicted_V ra dec poss1_peak_sigma poss2_peak_sigma".split())
    # A clean detection: strong on the plate, nothing on the second epoch.
    out["seen"] = np.where((out.poss1_peak_sigma >= 7) & (out.poss2_peak_sigma < 5), "yes",
                           np.where(out.poss2_peak_sigma >= 5, "star or field too close", "no"))
    out.to_csv(ROOT / "results" / "asteroid_checks.csv", index=False, lineterminator="\n")
    clean = out[out.seen != "star or field too close"]
    print(clean.assign(hit=clean.seen == "yes").groupby(["plate", "date_from"]).hit.agg(["sum", "size"]).to_string())
    print(clean[clean.seen == "yes"].to_string())
    draw(jobs, first, second, out)


def draw(jobs, first, second, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(3, 8, figsize=(11, 5.3), dpi=170)
    for row, label in enumerate(DATES):
        col = 0
        for source in ("Palomar log", "Hernandez table"):
            # Show the brightest clean fields, detections first.
            clean = out[(out.plate == label) & (out.date_from == source) & (out.seen != "star or field too close")]
            pick = clean.sort_values(["seen", "predicted_V"], ascending=[False, True]).index[:2]
            for i in pick:
                for (d, _), epoch in ((first[i], "1950s"), (second[i], "1990s")):
                    ax = axes[row, col]
                    n = d.shape[0]
                    m = d[n // 4:-n // 4, n // 4:-n // 4]
                    lo, hi = np.percentile(d, [5, 99.7])
                    ax.imshow(-m, cmap="gray", origin="lower", vmin=-hi, vmax=-lo)
                    c = (m.shape[0] - 1) / 2
                    ax.add_patch(plt.Circle((c, c), m.shape[0] * 14 / 120, fill=False, color="#257de0", lw=1.2))
                    ax.set_title(f"{jobs[i][3]}, V {jobs[i][5]:.1f}\n{epoch}", fontsize=7, color="#191919")
                    ax.set_xticks([]), ax.set_yticks([])
                    for s in ax.spines.values():
                        s.set_color("#cccccc")
                    col += 1
            for spare in range(col, 4 if source == "Palomar log" else 8):
                axes[row, spare].axis("off")
            col = 4
        axes[row, 0].set_ylabel(label, fontsize=10)
    fig.text(.30, .965, "Positions for the date in this note", ha="center", fontsize=10, weight="bold")
    fig.text(.73, .965, "Positions for the other date", ha="center", fontsize=10, weight="bold")
    fig.subplots_adjust(left=.035, right=.995, top=.87, bottom=.01, wspace=.06, hspace=.28)
    fig.savefig(ROOT / "figures" / "asteroids.png")


if __name__ == "__main__":
    main()
