"""Known objects in the field of each pair: Gaia DR3 stars to G = 17, moved to the date of the plates, from GAVO,
galaxies from the 2MASS extended source catalogue, from IRSA, and galaxies and nebulae of the NGC and IC, from GAVO (OpenNGC).
All by TAP, no login. Two catalogues because 2MASS leaves some bright galaxies out: NGC 3222 turned up as a false coincidence.

python fetch_gaia.py tuning | test
"""
import io
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
GAVO = "https://dc.g-vo.org/tap/"
IRSA = "https://irsa.ipac.caltech.edu/TAP/sync"
FAINT = 17
MOST = 5000000      # rows, never reached so far
REACH = 1.45        # radius of the circle over half the side of the square field, a little more than the square root of 2


def path_of(pair):
    return HERE/"data"/"gaia"/f"{pair}.npz"


def galaxies_of(pair):
    return HERE/"data"/"galaxies"/f"{pair}.npz"


def call(url, form=None, tries=30):
    """Read a page, waiting and asking again when the server is unwell."""
    data = urllib.parse.urlencode(form).encode() if form else None
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, data, timeout=600) as r:
                return r.geturl(), r.read()
        except OSError as error:
            print("  again:", error, file=sys.stderr, flush=True)
            time.sleep(min(10*(k+1), 60))
    raise SystemExit(f"No answer from {url}")


def ask(url, adql, **more):
    return call(url, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql, **more})


def queued(adql):
    """One queued job. The server stops direct queries after 25 seconds, too short for fields near the Milky Way."""
    for _ in range(3):
        job, _ = ask(GAVO+"async", adql, MAXREC=MOST)
        call(job+"/phase", {"PHASE": "RUN"})        # this server ignores the command when it comes with the query
        phase = "QUEUED"
        while phase in ("QUEUED", "EXECUTING"):
            time.sleep(10)
            phase = call(job+"/phase")[1].decode().strip()
        if phase == "COMPLETED":
            return pd.read_csv(io.BytesIO(call(job+"/results/result")[1]))
        print("  ", phase, call(job+"/error")[1][:300], file=sys.stderr, flush=True)
    raise SystemExit("The star query failed three times")


def fetch_stars(pair, ra, dec, half, year):
    t = queued("SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaia.dr3lite "
               f"WHERE DISTANCE(ra,dec,{ra:.5f},{dec:.5f}) < {half*REACH:.3f} AND phot_g_mean_mag < {FAINT}")
    if not 0 < len(t) < MOST:
        raise SystemExit(f"Bad star list for {pair}: {len(t)} rows")
    dt = year-2016.
    d = t.dec+t.pmdec.fillna(0)*dt/3.6e6
    r = (t.ra+t.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(d))) % 360
    path_of(pair).parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path_of(pair), id=t.source_id.to_numpy("int64"), ra=r.to_numpy(), dec=d.to_numpy(),
                        g=t.phot_g_mean_mag.to_numpy("f4"), moved=t.pmra.notna().to_numpy())
    return f"{len(t)} stars"


def fetch_galaxies(pair, ra, dec, half):
    """Position and radius in arcsec of everything that is neither a star nor an open cluster."""
    radius = half*REACH
    a = pd.read_csv(io.BytesIO(ask(IRSA, "SELECT ra,dec,r_k20fe FROM fp_xsc WHERE CONTAINS(POINT('ICRS',ra,dec),"
                                         f"CIRCLE('ICRS',{ra:.5f},{dec:.5f},{radius:.3f}))=1")[1]))
    b = pd.read_csv(io.BytesIO(ask(GAVO+"sync", "SELECT raj2000,dej2000,maj_ax_deg,obj_type FROM openngc.data "
                                                f"WHERE DISTANCE(raj2000,dej2000,{ra:.5f},{dec:.5f}) < {radius:.3f}", MAXREC=100000)[1]))
    b = b[~b.obj_type.isin(["*", "**", "*Ass", "OCl", "NonEx", "Dup", "Nova"])].dropna(subset=["raj2000", "dej2000"])
    galaxies_of(pair).parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(galaxies_of(pair), ra=np.append(a.ra, b.raj2000), dec=np.append(a.dec, b.dej2000),
                        size=np.append(a.r_k20fe.fillna(0), b.maj_ax_deg.fillna(0)*1800))
    return f"{len(a)} galaxies of 2MASS, {len(b)} objects of the NGC and IC"


def load(pair, path=path_of):
    with np.load(path(pair)) as f:
        return pd.DataFrame({c: f[c] for c in f.files})


if __name__ == "__main__":
    pairs = pd.read_csv(HERE/f"pairs-{sys.argv[1]}.csv")
    where = pd.read_csv(HERE/"data"/"solutions.csv").query("solution_num == 1").groupby("plate_id")[["ra_icrs", "dec_icrs", "fov1", "fov2"]].first()
    for p in pairs.itertuples():
        a, b = where.loc[p.plate_a], where.loc[p.plate_b]
        small = b if b.fov1 < a.fov1 else a       # the shared field is that of the smaller plate
        field = p.pair, small.ra_icrs, small.dec_icrs, max(small.fov1, small.fov2)/2+.3
        if not galaxies_of(p.pair).exists():
            print(time.strftime("%H:%M"), p.pair, fetch_galaxies(*field), flush=True)
        if not path_of(p.pair).exists():
            t = pd.Timestamp(p.start_ut)
            print(time.strftime("%H:%M"), p.pair, fetch_stars(*field, t.year+t.day_of_year/365.25), flush=True)
