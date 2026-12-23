"""Harvard cameras of 7 cm or more, side by side at one station, exposed together on one field before Sputnik. Plate records only."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent/"two-site-count"))
import count as C       # noqa: E402

pd.set_option("display.width", 200)
t = pd.read_pickle(C.HERE/"data"/"exposures.pkl")
out = []
for site in ("Harvard US", "Arequipa", "Boyden"):
    q = t[(t.site == site) & (t.aperture >= .07)].reset_index(drop=True)
    q = q[~q.duplicated("id", keep=False)].reset_index(drop=True)       # one exposure per plate
    i, j = C.overlaps(q, same_site=True)
    area, hours = C.coverage(q, i, j, heights=(np.inf,), points=200)
    longer = np.maximum(q.seconds.to_numpy()[i], q.seconds.to_numpy()[j])/3600
    r = pd.DataFrame({"plate_a": q.id.to_numpy()[i], "plate_b": q.id.to_numpy()[j], "camera_a": q.camera.to_numpy()[i], "camera_b": q.camera.to_numpy()[j],
                      "site": site, "start_a": q.start.to_numpy()[i], "start_b": q.start.to_numpy()[j], "seconds_a": q.seconds.to_numpy()[i],
                      "seconds_b": q.seconds.to_numpy()[j], "ra_a": q.ra.to_numpy()[i], "dec_a": q.dec.to_numpy()[i], "ra_b": q.ra.to_numpy()[j],
                      "dec_b": q.dec.to_numpy()[j], "field_a": q.field.to_numpy()[i], "field_b": q.field.to_numpy()[j],
                      "hours": hours, "share": hours/longer, "area": area[:, 0]})
    out.append(r[r.area > 1])
r = pd.concat(out, ignore_index=True)
r["coverage"] = r.area*r.hours
r.to_csv(HERE/"data"/"all-pairs.csv", index=False)
print("pairs", len(r), "coverage", round(r.coverage.sum()))
good = r[(r.share >= .7) & (r.hours >= .4)]
print("mostly simultaneous and at least 24 minutes:", len(good), round(good.coverage.sum()))
k = [" + ".join(sorted(x)) for x in zip(good.camera_a.str[8:], good.camera_b.str[8:])]
g = good.groupby([good.site, k]).agg(pairs=("coverage", "size"), coverage=("coverage", "sum"), per_pair=("coverage", "median"), area=("area", "median"),
                                     hours=("hours", "median"), y0=("start_a", "min"), y1=("start_a", "max"))
for c in ("y0", "y1"):
    g[c] = (1858.87+g[c]/365.25).astype(int)
print(g[g.pairs >= 15].sort_values("coverage", ascending=False).head(24).round(1).to_string())
