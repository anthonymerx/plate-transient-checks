"""Final verdict on what vet.py left, from the sharp cutouts. python verdict.py tuning | wrong-tuning | test | wrong-test"""
import sys

import numpy as np
import pandas as pd

import match as M
import sheet
from fetch import HERE, check_lock, listed

if __name__ == "__main__":
    name = sys.argv[1]
    check_lock(name)
    stars = M.Stars()
    points = pd.read_csv(HERE/"results"/f"{name}-points.csv")
    pixel = pd.read_csv(HERE/"results"/f"{name}-pairs.csv").set_index("pair")[["pixel_a", "pixel_b"]].max(axis=1)
    night = pd.read_csv(listed(name)).set_index("pair").night
    rows = []
    for (pair, ra, dec), g in pd.read_csv(HERE/"results"/f"{name}-cutouts.csv").groupby(["pair", "ra", "dec"], sort=False):
        h = points[points.pair == pair]
        d = np.hypot((h.ra-ra)*np.cos(np.radians(dec)), h.dec-dec)
        verdict, found = sheet.judge(g, h.loc[d.idxmin()], pixel[pair], stars, int(night[pair][:4])+.5)
        rows.append({"pair": pair, "ra": ra, "dec": dec, "mag_a": h.mag_a[d.idxmin()], "mag_b": h.mag_b[d.idxmin()], "verdict": verdict,
                     "plates": " ".join(f.split("-")[0] for f in found), "stars": " ".join(str(f[1]) for f in found.values())})
    t = pd.DataFrame(rows)
    t.to_csv(HERE/"results"/f"{name}-verdicts.csv", index=False, lineterminator="\n")
    print(t.verdict.value_counts().to_dict())
    print(t[~t.verdict.isin(["there on other nights"])].to_string())
