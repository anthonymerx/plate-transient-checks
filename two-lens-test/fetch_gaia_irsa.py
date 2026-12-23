"""The star lists of fetch_gaia.py from IRSA instead of GAVO. Same catalogue (Gaia DR3), same limits, same files.

Later addition of 23 December 2026: GAVO accepted queued jobs for hours without running them.

python fetch_gaia_irsa.py check      compares two practice fields with the lists from GAVO
python fetch_gaia_irsa.py test
"""
import io
import sys
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

import fetch_gaia as g

SLICES = [-5, 13, 14, 14.8, 15.4, 15.9, 16.3, 16.7, g.FAINT]


def ask(adql, tries=4):
    form = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}
    for k in range(tries):
        try:
            request = urllib.request.Request(g.IRSA, urllib.parse.urlencode(form).encode(), {"User-Agent": "plate-records"})
            with urllib.request.urlopen(request, timeout=900) as r:
                return pd.read_csv(io.BytesIO(r.read()))
        except (OSError, pd.errors.ParserError) as error:
            print("  again:", error, file=sys.stderr, flush=True)
            time.sleep(30*(k+1))
    raise SystemExit("IRSA did not answer")


def stars(ra, dec, half):
    """All stars to G = 17 in the circle that fetch_gaia.py uses. The rows are counted by a second query."""
    where = f"FROM gaia_dr3_source WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.5f},{dec:.5f},{half*g.REACH:.3f}))=1 AND phot_g_mean_mag < {g.FAINT}"
    n = int(ask("SELECT COUNT(*) AS n "+where).iloc[0, 0])
    columns = "SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag "
    if n < 150000:
        t = ask(columns+where)
    else:
        t = pd.concat([ask(columns+where+f" AND phot_g_mean_mag >= {a} AND phot_g_mean_mag < {b}") for a, b in zip(SLICES, SLICES[1:])], ignore_index=True)
    if len(t) != n or t.source_id.nunique() != n:
        raise SystemExit(f"{len(t)} rows instead of {n}")
    return t


def moved(t, year):
    """As in fetch_gaia.fetch_stars."""
    dt = year-2016.
    d = t.dec+t.pmdec.fillna(0)*dt/3.6e6
    r = (t.ra+t.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(d))) % 360
    return {"id": t.source_id.to_numpy("int64"), "ra": r.to_numpy(), "dec": d.to_numpy(), "g": t.phot_g_mean_mag.to_numpy("f4"), "moved": t.pmra.notna().to_numpy()}


def fields(name):
    pairs = pd.read_csv(g.HERE/f"pairs-{name}.csv")
    where = pd.read_csv(g.HERE/"data"/"solutions.csv").query("solution_num == 1").groupby("plate_id")[["ra_icrs", "dec_icrs", "fov1", "fov2"]].first()
    for p in pairs.itertuples():
        a, b = where.loc[p.plate_a], where.loc[p.plate_b]
        small = b if b.fov1 < a.fov1 else a
        t = pd.Timestamp(p.start_ut)
        yield p.pair, small.ra_icrs, small.dec_icrs, max(small.fov1, small.fov2)/2+.3, t.year+t.day_of_year/365.25


if __name__ == "__main__":
    if sys.argv[1] == "check":
        for pair, ra, dec, half, year in fields("tuning"):
            if pair not in ("277-276", "362-363"):
                continue
            old, new = g.load(pair).sort_values("id"), pd.DataFrame(moved(stars(ra, dec, half), year)).sort_values("id")
            same = len(old) == len(new) and (old.id.to_numpy() == new.id.to_numpy()).all()
            print(pair, len(old), len(new), "same stars:", same, end=" ")
            if same:
                off = np.hypot((old.ra.to_numpy()-new.ra.to_numpy())*np.cos(np.radians(new.dec.to_numpy())), old.dec.to_numpy()-new.dec.to_numpy())*3.6e6
                print("largest difference %.3f mas, %.4f mag, motion flags equal: %s" % (off.max(), np.abs(old.g.to_numpy()-new.g.to_numpy()).max(), (old.moved.to_numpy() == new.moved.to_numpy()).all()), end="")
            print(flush=True)
    else:
        every = list(fields(sys.argv[1]))
        for turn in range(3):
            for pair, ra, dec, half, year in every:
                try:
                    if not g.galaxies_of(pair).exists():
                        g.fetch_galaxies(pair, ra, dec, half)
                    if not g.path_of(pair).exists():
                        t = stars(ra, dec, half)
                        g.path_of(pair).parent.mkdir(parents=True, exist_ok=True)
                        np.savez_compressed(g.path_of(pair), **moved(t, year))
                        print(time.strftime("%d %b %H:%M"), pair, len(t), "stars", flush=True)
                except SystemExit as error:
                    print(time.strftime("%d %b %H:%M"), pair, "later:", str(error)[:100], flush=True)
        print("done", sum(g.path_of(p[0]).exists() and g.galaxies_of(p[0]).exists() for p in every), "of", len(every), flush=True)
