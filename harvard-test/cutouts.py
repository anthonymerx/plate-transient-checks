"""Sharp cutouts of the points that nothing known explains: both plates, and the same place on plates of other nights.

python cutouts.py tuning | test
"""
import base64
import gzip
import sys

import numpy as np
import pandas as pd
from astropy.io import fits

import depth
import match as M
from fetch import HERE, check_lock, listed
from vet import KNOCK

OTHER = 3           # plates of other nights for each place
FOLDER = HERE/"data"/"cutouts"


def locked():
    """Test plates stay closed until the plan is posted, also as comparison plates."""
    if (HERE/"PLAN-POSTED.txt").exists():
        return set()
    t = pd.read_csv(HERE/"pairs-test.csv")
    return {*t.plate_a, *t.plate_b}


def cutout(plate, solution, ra, dec):
    path = FOLDER/f"{plate}-{solution}-{ra:.3f}{dec:+.3f}.fits"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        r = depth.post("cutout", {"plate_id": plate, "solution_number": int(solution), "center_ra_deg": float(ra), "center_dec_deg": float(dec)})
        if not isinstance(r, str):
            return None
        path.write_bytes(gzip.decompress(base64.b64decode(r)))
    return path


def others(ra, dec, plate, mjd, closed):
    """Deep plates of the same camera, or another good one, at least 20 days away."""
    e = depth.exposures(ra, dec, 15020, 36000)
    if not len(e):
        return []
    e["plate"] = e.series+e.platenum.astype(int).astype(str).str.zfill(5)
    e["limit"] = pd.to_numeric(e.limMagAtlas, errors="coerce").fillna(pd.to_numeric(e.limMagApass, errors="coerce"))
    e["mjd"] = (pd.to_datetime(e.expdate.str.replace(r"\.\d*Z?$|Z$", "", regex=True), errors="coerce")-pd.Timestamp("1858-11-17"))/pd.Timedelta(days=1)
    e = e[(e.wcssource.str.lower() == "imwcs") & (e.limit >= 13.5) & ((e.mjd-mjd).abs() > 20) & ~e.plate.isin(closed)].drop_duplicates("plate")
    camera = plate.rstrip("0123456789")
    fine = {"mc", "ma", "ir", "i", "a", "mf", "b", "md"}
    e["rank"] = np.where(e.series == camera, 0, np.where(e.series.isin(fine), 1, 2))
    e = e.sort_values(["rank", "limit"], ascending=[True, False])
    return [(r.plate, int(r.solnum), r.expdate[:10], round(r.limit, 1)) for r in e.head(OTHER).itertuples()]


def left(name):
    """One row for each unexplained place."""
    t = pd.read_csv(HERE/"results"/f"{name}-vetted.csv", keep_default_na=False)
    t = t[(t.nebula == "") & (t.variable == "") & ((t.asteroid == "") | (t.asteroid == "no answer")) & (t.there_again.astype(int) < 2) & (t.knocked.astype(float) < KNOCK)].copy()
    v = M.unit(t.ra.astype(float), t.dec.astype(float))
    first = [min(q) for q in M.cKDTree(v).query_ball_point(v, M.chord(60))]
    return t[np.array(first) == np.arange(len(t))]


if __name__ == "__main__":
    name = sys.argv[1]
    check_lock(name)
    closed = locked()
    pairs = pd.read_csv(listed(name)).set_index("pair")
    scale = pd.read_csv(HERE/"results"/f"{name}-pairs.csv").set_index("pair")
    rows = []
    for h in left(name).itertuples():
        a, b = h.pair.split("-")
        q = pairs.loc[h.pair]
        mjd = (pd.Timestamp(q.start_ut)-pd.Timestamp("1858-11-17"))/pd.Timedelta(days=1)
        sharp = a if scale.pixel_a[h.pair] < scale.pixel_b[h.pair] else b
        ra, dec = float(h.ra), float(h.dec)
        for role, x in [("a", (a, 0, q.night, "")), ("b", (b, 0, q.night, ""))]+[("other", x) for x in others(ra, dec, sharp, mjd, closed)]:
            try:
                path = cutout(x[0], x[1], ra, dec)
            except SystemExit as error:
                print("  no cutout:", x, error, file=sys.stderr, flush=True)
                path = None
            if path is not None:
                rows.append({"pair": h.pair, "ra": ra, "dec": dec, "role": role, "plate": x[0], "night": x[2], "limit": x[3], "file": path.name})
        print(h.pair, ra, dec, len(rows), flush=True)
        pd.DataFrame(rows).to_csv(HERE/"results"/f"{name}-cutouts.csv", index=False, lineterminator="\n")
