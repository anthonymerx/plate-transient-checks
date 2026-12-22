"""Download detections for the plates of a pair list from APPLAUSE DR4 (TAP, no login).

python fetch_sources.py tuning
python fetch_sources.py test       refuses until PLAN-POSTED.txt holds the public address of the plan

Each plate was scanned once or twice and each scan has its own list. Source numbers start with the number of the
processing run, so asking for a range of them is quick. Asking by plate number runs into the server's time limit.
The database is often full. Then this waits and asks again, one request at a time.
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
URL = "https://www.plate-archive.org/tap/sync"
SKY = ("source_id,plate_id,scan_id,solution_num,ra_icrs,dec_icrs,natmag,phot_range_flags,gaiaedr3_id,gaiaedr3_dist,"
       "annular_bin,sextractor_flags,model_prediction")
SHAPE = "source_id,x_source,y_source,elongation,flux_radius,flux_max,isoarea,flag_clean"
WAIT = 25


def check_lock(name):
    """No test plate is opened before the plan is public."""
    posted = HERE/"PLAN-POSTED.txt"
    if name != "tuning" and not (posted.exists() and "http" in posted.read_text()):
        raise SystemExit("Locked: post the plan first and put its address in PLAN-POSTED.txt")


def query(adql, hours=6):
    from astropy.io.votable import parse
    form = {"REQUEST": "doQuery", "LANG": "ADQL", "MAXREC": 5000000, "QUERY": adql}
    end = time.time()+hours*3600
    while time.time() < end:
        try:
            with urllib.request.urlopen(URL, urllib.parse.urlencode(form).encode(), timeout=300) as r:
                data = r.read()
        except urllib.error.HTTPError as error:
            data = error.read()
        except OSError:
            data = b"connection"
        if b'name="QUERY_STATUS" value="OK"' in data[:4000]:
            t = parse(io.BytesIO(data)).get_first_table().to_table().to_pandas()
            for c in t.columns[t.dtypes == object]:
                t[c] = t[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)
            return t
        if b"connection" not in data and b"timeout" not in data and b"502" not in data and b"504" not in data:
            raise SystemExit(data[:800].decode(errors="replace"))
        time.sleep(WAIT)
    raise SystemExit("The archive stayed busy")


def path_of(plate):
    return HERE/"data"/"sources"/f"{plate}.npz"


def fetch(plate, runs):
    parts = []
    for run in runs:
        first = 40000000000000+int(run)*10000000
        where = f"WHERE source_id BETWEEN {first} AND {first+9999999}"
        t = query(f"SELECT {SKY} FROM applause_dr4.source_calib {where}")
        s = query(f"SELECT {SHAPE} FROM applause_dr4.source {where}")
        both = t.merge(s, on="source_id", how="inner", validate="one_to_one")
        if not len(t) or len(both) != len(t) or set(t.plate_id) != {plate}:
            raise SystemExit(f"plate {plate} run {run}: {len(t)} positions, {len(s)} shapes, {len(both)} in both")
        parts.append(both.assign(run=run))
    t = pd.concat(parts)
    star = t.pop("gaiaedr3_id").fillna(0).astype("int64").to_numpy()
    path = path_of(plate)
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_suffix(".part.npz")
    np.savez_compressed(part, gaiaedr3_id=star, **{c: t[c].to_numpy() for c in t})
    part.rename(path)
    return len(t)


def load(plate):
    with np.load(path_of(plate)) as f:
        return pd.DataFrame({c: f[c] for c in f.files})


if __name__ == "__main__":
    name = sys.argv[1]
    check_lock(name)
    pairs = pd.read_csv(HERE/f"pairs-{name}.csv")
    runs = pd.read_csv(HERE/"data"/"solutions.csv").groupby("plate_id").process_id.unique()
    for p in pd.unique(pairs[["plate_a", "plate_b"]].to_numpy().ravel()):
        if not path_of(p).exists():
            print(time.strftime("%H:%M"), p, fetch(p, sorted(runs[p])), flush=True)
