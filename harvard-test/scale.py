"""Flashes like Busko's that the locked test should show, scaled from the practice pairs for each kind of camera pair. Records and practice results only."""
import numpy as np
import pandas as pd

from expect import RATE, share
from fetch import HERE, listed

if __name__ == "__main__":
    pairs = {n: pd.read_csv(listed(n)).set_index("pair") for n in ("tuning", "test")}
    for t in pairs.values():
        t["coverage"] = t.area_deg2*t.shared_minutes/60
    rows = pd.read_csv(HERE/"results"/"tuning-pairs.csv")
    rows = rows[rows.left_out.isna()].set_index("pair")
    eff = dict(list(pd.read_csv(HERE/"results"/"tuning-efficiency.csv").groupby("pair")))
    q = pairs["tuning"]
    rows["flashes"] = [RATE*rows.area[p]*rows.hours[p]*share(eff[p], max(q.minutes_a[p], q.minutes_b[p]), rows.limit[p]) for p in rows.index]
    t = pd.DataFrame({"pairs": pairs["test"].groupby("kind").size(), "coverage": pairs["test"].groupby("kind").coverage.sum(),
                      "practice": q.groupby("kind").coverage.sum(), "flashes": rows.groupby("kind").flashes.sum()})
    t["expected"] = t.flashes/t.practice*t.coverage
    print(t.round(1).to_string())
    print("practice %.1f, test %.0f, counted as seven events instead of eleven %.0f" % (rows.flashes.sum(), t.expected.sum(), t.expected.sum()*7/11))
    print("no flash at all: rate below %.2f%% of Busko's (95%%, seven events)" % (100*3/(t.expected.sum()*7/11)))
    print("chance points before vetting: practice %.2f, test about %.0f" % (rows.chance.sum(), rows.chance.sum()/len(rows)*len(pairs["test"])))
