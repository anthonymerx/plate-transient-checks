"""Freeze the Harvard sample from plate records only. Writes pairs-test.csv and pairs-tuning.csv."""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SEED = 19520719
KINDS = ("bm + rh", "rh + rl", "bm + rl", "ax + rb", "md + rh", "bm + i", "ir + rh", "bm + ir", "b + rb", "mf + rb", "mc + md", "ma + rl", "b + mf")
PER_KIND = 4       # practice pairs of each kind of camera pair, whole nights
KEEP = ["pair", "plate_a", "plate_b", "kind", "site", "night", "start_ut", "minutes_a", "minutes_b", "shared_minutes", "area_deg2", "ra", "dec"]


def candidates():
    r = pd.read_csv(HERE/"data"/"all-pairs.csv")
    n = {"pairs of cameras of 7 cm or more": len(r)}
    r = r[(r.share >= .7) & (r.hours >= .4) & (r.area >= 5)].copy()
    n["at least 24 minutes and 70% together, 5 square degrees"] = len(r)
    r["kind"] = [" + ".join(sorted(x)) for x in zip(r.camera_a.str[8:], r.camera_b.str[8:])]
    r = r[r.kind.isin(KINDS)]
    n["camera pairs that reach magnitude 13 or more"] = len(r)
    longitude = np.where(r.site == "Boyden", 26.4, -71.3)
    r["night"] = [(pd.Timestamp("1858-11-17")+pd.Timedelta(days=float(d))).strftime("%Y-%m-%d") for d in np.floor(r.start_a+longitude/360-.5)]
    start = np.maximum(r.start_a, r.start_b)
    r["start_ut"] = [(pd.Timestamp("1858-11-17")+pd.Timedelta(days=float(d))).strftime("%Y-%m-%d %H:%M:%S") for d in start]
    for k in "ab":
        r["plate_"+k] = r["plate_"+k].str[1:]
        r["minutes_"+k] = (r["seconds_"+k]/60).round(1)
    r["shared_minutes"] = (r.hours*60).round(1)
    r["area_deg2"] = r.area.round(1)
    r["ra"], r["dec"] = r.ra_a.round(3), r.dec_a.round(3)
    r["pair"] = r.plate_a+"-"+r.plate_b
    r = r.sort_values(["start_ut", "plate_a", "plate_b"]).drop_duplicates("pair")
    return r[KEEP].reset_index(drop=True), n


def split(g):
    """Whole nights for practice, so that no plate is in both lists."""
    rng = np.random.default_rng(SEED)
    nights = set()
    for kind in KINDS:
        q = g[g.kind == kind]
        for night in rng.permutation(np.unique(q.night)):
            if q.night.isin(nights).sum() >= PER_KIND:
                break
            nights.add(night)
    tuning = g.night.isin(nights)
    return g[tuning], g[~tuning]


if __name__ == "__main__":
    g, n = candidates()
    print(n)
    for name, t in zip(("tuning", "test"), split(g)):
        text = t.to_csv(index=False, lineterminator="\n")
        (HERE/f"pairs-{name}.csv").write_bytes(text.encode())
        plates = {*t.plate_a, *t.plate_b}
        cover = t.area_deg2*t.shared_minutes/60
        print(name, len(t), "pairs", t.night.nunique(), "nights", len(plates), "plates", "%.0f sq deg h (sum over pairs)" % cover.sum(),
              t.night.min(), t.night.max(), "SHA-256", hashlib.sha256(text.encode()).hexdigest())
        print(cover.groupby(t.kind).agg(["size", "sum"]).round(0).astype(int).T.to_string())
