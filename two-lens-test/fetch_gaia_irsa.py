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
                data = r.read()
            if data[:1] == b"<":        # an error comes as an ordinary page
                raise OSError(data[-600:].decode(errors="replace")[:200])
            return pd.read_csv(io.BytesIO(data))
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


def direction(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)], -1)


def part(a, d, small):
    """A small circle from GAVO's direct queries, which allow 25 seconds each. IRSA does not finish crowded fields."""
    where = f"FROM gaia.dr3lite WHERE DISTANCE(ra,dec,{a:.5f},{d:.5f}) < {small:.3f} AND phot_g_mean_mag < {g.FAINT}"
    for k in range(8):
        try:
            data = g.ask(g.GAVO+"sync", "SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag "+where, MAXREC=g.MOST)[1]
            count = g.ask(g.GAVO+"sync", "SELECT COUNT(*) AS n "+where)[1]
            t, n = pd.read_csv(io.BytesIO(data)), int(pd.read_csv(io.BytesIO(count)).iloc[0, 0])
            if len(t) == n:
                return t
        except (ValueError, KeyError, pd.errors.ParserError):
            pass
        time.sleep(10*(k+1))
    raise SystemExit(f"no complete answer for a part at {a:.2f} {d:.2f}")


def stars_in_parts(ra, dec, half, small=1.):
    """The same list for fields near the Milky Way, put together from overlapping circles that the service can finish."""
    reach, v = half*g.REACH, direction(ra, dec)
    east = np.array([-np.sin(np.radians(ra)), np.cos(np.radians(ra)), 0.])
    north = np.cross(v, east)
    step, parts = small*1.7, []         # less than the square root of 3, so that a net of triangles leaves no gap
    rows = int(reach/(step*.866))+2
    for i in range(-rows, rows+1):
        for j in range(-rows-1, rows+2):
            x, y = (j+(i % 2)/2)*step, i*step*.866
            r = np.radians(np.hypot(x, y))
            if np.degrees(r) > reach+small:
                continue
            w = v*np.cos(r)+(east*x+north*y)/max(np.hypot(x, y), 1e-9)*np.sin(r)
            a, d = np.degrees(np.arctan2(w[1], w[0])) % 360, np.degrees(np.arcsin(w[2]))
            parts.append(part(a, d, small))
    t = pd.concat(parts).drop_duplicates("source_id")
    return t[direction(t.ra.to_numpy(), t.dec.to_numpy())@direction(round(ra, 5), round(dec, 5)) > np.cos(np.radians(round(reach, 3)))].reset_index(drop=True)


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
            how = {"277-276": stars, "362-363": stars, "213-214": stars_in_parts}.get(pair)
            if how is None or (len(sys.argv) > 2 and pair != sys.argv[2]):
                continue
            old, new = g.load(pair).sort_values("id"), pd.DataFrame(moved(how(ra, dec, half), year)).sort_values("id")
            print(pair, "only at GAVO:", len(set(old.id)-set(new.id)), "only at IRSA:", len(set(new.id)-set(old.id)), flush=True)
            same = len(old) == len(new) and (old.id.to_numpy() == new.id.to_numpy()).all()
            print(pair, len(old), len(new), "same stars:", same, end=" ")
            if same:
                off = np.hypot((old.ra.to_numpy()-new.ra.to_numpy())*np.cos(np.radians(new.dec.to_numpy())), old.dec.to_numpy()-new.dec.to_numpy())*3.6e6
                print("largest difference %.3f mas, %.4f mag, motion flags equal: %s" % (off.max(), np.abs(old.g.to_numpy()-new.g.to_numpy()).max(), (old.moved.to_numpy() == new.moved.to_numpy()).all()), end="")
            print(flush=True)
    else:
        every = list(fields(sys.argv[1]))
        for turn in range(int(sys.argv[2]) if len(sys.argv) > 2 else 0, 3):      # start with 1 to go straight to the parts
            for pair, ra, dec, half, year in every:
                try:
                    if not g.galaxies_of(pair).exists():
                        g.fetch_galaxies(pair, ra, dec, half)
                    if not g.path_of(pair).exists():
                        t = (stars if turn == 0 else stars_in_parts)(ra, dec, half)
                        g.path_of(pair).parent.mkdir(parents=True, exist_ok=True)
                        np.savez_compressed(g.path_of(pair), **moved(t, year))
                        print(time.strftime("%d %b %H:%M"), pair, len(t), "stars", flush=True)
                except SystemExit as error:
                    print(time.strftime("%d %b %H:%M"), pair, "later:", str(error)[:100], flush=True)
        print("done", sum(g.path_of(p[0]).exists() and g.galaxies_of(p[0]).exists() for p in every), "of", len(every), flush=True)
