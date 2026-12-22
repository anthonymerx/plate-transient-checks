"""Compare the list of affected plates with clocks measured by someone else. Added after the main result.

Damian Faye measured plate clocks from asteroids (https://github.com/damianfye/applause-plate-clocks, MIT licence).
The method looks up to three hours either side of the archive's time. A plate dated a day late should give no clock.
"""
import io
import urllib.request
from math import comb
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
URL = ("https://raw.githubusercontent.com/damianfye/applause-plate-clocks/"
       "d36f1f8574f4cf4ba7583e69d565de06b244f1e4/results/clocks_applause.csv")


def compare(clocks):
    """Plates of collections 107 to 111 with an asteroid expected on them, by collection."""
    affected = set(pd.read_csv(HERE/"results"/"affected.csv").plate_id)
    t = clocks[clocks.archive_id.between(107, 111) & (clocks.n_pred > 0)]
    t = t.assign(affected=t.plate_id.isin(affected), clock=t.dt_hours.notna())
    t = t.groupby(["archive_id", "affected"]).clock.agg(["size", "sum"]).unstack(fill_value=0)
    return pd.DataFrame({"late_plates": t["size"][True], "late_with_clock": t["sum"][True],
                         "other_plates": t["size"][False], "other_with_clock": t["sum"][False]})


def chance_of_none(t):
    """Probability that no affected plate gives a clock if they were like the others in their collection."""
    p = 1.
    for r in t.itertuples():
        hits = r.late_with_clock+r.other_with_clock
        p *= comb(r.other_plates, hits)/comb(r.late_plates+r.other_plates, hits)
    return p


if __name__ == "__main__":
    table = compare(pd.read_csv(io.BytesIO(urllib.request.urlopen(URL, timeout=90).read())))
    print(table.to_string())
    print(table.sum().to_string())
    print("chance of no clock on any late plate, within collections: %.1g" % chance_of_none(table))
