"""Which date puts the asteroid on the plate? See PROTOCOL.md.

python asteroids.py                 count the stored results
python asteroids.py 65812 69878     query the archive again for these plates and compare
"""
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RESULT = HERE/"results"/"asteroids.csv"


def gaia(ra, dec):
    """Gaia DR3 stars brighter than G = 15 within 12 arcminutes."""
    query = urllib.parse.urlencode({"-source": "I/355/gaiadr3", "-c": f"{ra:.5f} {dec:+.5f}", "-c.rm": 12,
                                    "-out": "RA_ICRS,DE_ICRS,Gmag", "-out.max": 20000})+"&Gmag=%3C15"
    for host in ("vizier.cfa.harvard.edu", "vizier.nao.ac.jp", "vizier.cds.unistra.fr"):
        try:
            text = urllib.request.urlopen(f"https://{host}/viz-bin/asu-tsv?{query}", timeout=90).read().decode()
        except OSError:
            continue
        if "RA_ICRS" in text:
            rows = []
            for line in text.splitlines():
                try:
                    rows.append([float(v) for v in line.split("\t")])
                except ValueError:
                    pass
            return np.array([r for r in rows if len(r) == 3]).reshape(-1, 3)
    raise SystemExit("No VizieR mirror answered")


def sources(plate, ra, dec):
    """The archive's own detections in a box of 0.2 degrees."""
    from fetch import query
    w = .1/np.cos(np.radians(dec))
    t = query("SELECT source_id,ra_icrs,dec_icrs FROM applause_dr4.source_calib "
              f"WHERE plate_id={plate} AND ra_icrs BETWEEN {ra-w:.5f} AND {ra+w:.5f} "
              f"AND dec_icrs BETWEEN {dec-.1:.5f} AND {dec+.1:.5f}").to_pandas()
    return t[["ra_icrs", "dec_icrs"]].astype(float).to_numpy()


def nearest(found, stars, ra, dec):
    """Distance to the nearest detection within 20 arcseconds that is not a Gaia star, or None."""
    c = np.cos(np.radians(dec))
    best = None
    for x in found:
        d = np.hypot((x[0]-ra)*c, x[1]-dec)*3600
        if d < 20 and (not len(stars) or np.hypot((stars[:, 0]-x[0])*c, stars[:, 1]-x[1]).min()*3600 > 10):
            best = d if best is None else min(best, d)
    return best


def count(t):
    for affected, part in t.groupby("affected"):
        print("affected plates" if affected else "control plates ", len(part),
              "| found at the logged night:", int(part.night_hit.sum()), "| at the other date:", int(part.other_hit.sum()),
              "| chance hits per position: %.3f, %.3f" % (part.night_controls.sum()/8/len(part), part.other_controls.sum()/8/len(part)))


if __name__ == "__main__":
    table = pd.read_csv(RESULT)
    count(table)
    for plate in map(int, sys.argv[1:]):
        r = table[table.plate_id == plate].iloc[0]
        for tag in ("night", "other"):
            ra, dec = r[tag+"_ra"], r[tag+"_dec"]
            d = nearest(sources(plate, ra, dec), gaia(ra, dec), ra, dec)
            print(plate, r["name"], tag, "now:", None if d is None else round(d, 1), "stored:", r[tag+"_distance"])
