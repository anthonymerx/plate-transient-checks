"""Freeze the sample. Uses plate records only, never detections. Writes pairs-test.csv and pairs-tuning.csv.

Input: pairs-lippert.csv (from find_pairs.py) and data/plates.csv (archive records of those plates).
"""
import hashlib
import itertools
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SEED = 19570815
TUNING_PAIRS = 14
OPENED = {170, 171}     # detections of 170 were downloaded, unread, before the plan existed. The pair may only be used for tuning.
SPOILED = re.compile("doppelt|extrafokal|schief", re.I)     # doubled images, out of focus, tilted on purpose
KEEP = ["pair", "plate_a", "plate_b", "lens_a", "lens_b", "night", "start_ut", "shared_seconds", "area_deg2"]


def candidates():
    g = pd.read_csv(HERE/"pairs-lippert.csv").drop_duplicates(["plate_a", "plate_b"])
    plates = pd.read_csv(HERE/"data"/"plates.csv").set_index("plate_id")
    single = plates[(plates.numexp == 1) & (plates.method_code == 1)].index
    spoiled = plates[plates.notes.fillna("").map(lambda s: bool(SPOILED.search(s)))].index
    counts = {"pairs": len(g)}
    g = g[g.plate_a.isin(single) & g.plate_b.isin(single)]
    counts["one exposure on both"] = len(g)
    g = g[~g.plate_a.isin(spoiled) & ~g.plate_b.isin(spoiled)]
    counts["not doubled, out of focus or tilted"] = len(g)
    g = g.rename(columns={"ota_name_a": "lens_a", "ota_name_b": "lens_b"})
    g["area_deg2"] = (np.minimum(g.fov1_a, g.fov1_b)*np.minimum(g.fov2_a, g.fov2_b)).round(2)
    g["night"] = (pd.to_datetime(g.start_ut)-pd.Timedelta(hours=12)).dt.strftime("%Y-%m-%d")
    g["pair"] = g.plate_a.astype(str)+"-"+g.plate_b.astype(str)
    return g.sort_values(["start_ut", "plate_a", "plate_b"])[KEEP].reset_index(drop=True), counts


def split(g):
    """Whole nights go to tuning, so that no tuning plate or sky condition is shared with the test."""
    nights = [g[g.plate_a.isin(OPENED) | g.plate_b.isin(OPENED)].night.iloc[0]]
    rest = np.array(sorted(set(g.night)-set(nights)))
    for n in np.random.default_rng(SEED).permutation(rest):
        if g.night.isin(nights).sum() >= TUNING_PAIRS:
            break
        nights.append(n)
    tuning = g.night.isin(nights)
    return g[tuning], g[~tuning]


def wrong_nights(t):
    """Plates of one list that show the same field through different lenses on different nights. No flash can be on both."""
    where = pd.read_csv(HERE/"data"/"solutions.csv").query("solution_num == 1").groupby("plate_id")[["ra_icrs", "dec_icrs", "fov1", "fov2"]].first()
    plates = {}
    for p in t.itertuples():
        plates.setdefault(p.plate_a, (p.lens_a, p.night, p.pair))
        plates.setdefault(p.plate_b, (p.lens_b, p.night, p.pair))
    rows = []
    for a, b in itertools.combinations(plates, 2):
        (la, na, pa), (lb, nb, _) = plates[a], plates[b]
        if la == lb or na == nb:
            continue
        p, q = where.loc[a], where.loc[b]
        dx = abs((p.ra_icrs-q.ra_icrs+180) % 360-180)*np.cos(np.radians(p.dec_icrs))
        wide = min(p.fov1, q.fov1, (p.fov1+q.fov1)/2-dx)
        high = min(p.fov2, q.fov2, (p.fov2+q.fov2)/2-abs(p.dec_icrs-q.dec_icrs))
        if wide > 0 and high > 0 and wide*high >= 5:
            rows.append([a, b, la, lb, na, nb, pa, round(wide*high, 1)])
    return pd.DataFrame(rows, columns="plate_a plate_b lens_a lens_b night_a night_b field_of area_deg2".split())


if __name__ == "__main__":
    g, counts = candidates()
    print(counts)
    for name, t in zip(("tuning", "test"), split(g)):
        text = t.to_csv(index=False, lineterminator="\n")
        (HERE/f"pairs-{name}.csv").write_bytes(text.encode())
        lenses = ["+".join(sorted(x)) for x in zip(t.lens_a, t.lens_b)]
        exposure = t.area_deg2*t.shared_seconds/3600
        print(name, len(t), "pairs", t.night.nunique(), "nights", "%.1f h" % (t.shared_seconds.sum()/3600), "%.0f sq deg h" % exposure.sum(),
              "SHA-256", hashlib.sha256(text.encode()).hexdigest())
        print(exposure.groupby(lenses).agg(["size", "sum"]).round(0).to_string())
        w = wrong_nights(t)
        text = w.to_csv(index=False, lineterminator="\n")
        (HERE/f"wrong-nights-{name}.csv").write_bytes(text.encode())
        print("wrong nights", len(w), "%.0f sq deg, right nights %.0f" % (w.area_deg2.sum(), t.area_deg2.sum()),
              "SHA-256", hashlib.sha256(text.encode()).hexdigest())
