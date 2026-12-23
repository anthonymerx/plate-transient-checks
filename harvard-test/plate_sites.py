"""Place of every plate in the lists. sites.csv settles a camera's year. Where that is not certain, the plate's own record decides. Records only.

Writes plate-sites.csv, which heights.py reads first.
"""
import pandas as pd

import heights
import sites
from fetch import HERE

if __name__ == "__main__":
    rows, asked = {}, 0
    for name in ("pairs-tuning", "pairs-test", "wrong-nights-tuning", "wrong-nights-test"):
        for q in pd.read_csv(HERE/f"{name}.csv").itertuples():
            for plate, night in ((q.plate_a, q.start_ut), (q.plate_b, getattr(q, "night_b", q.start_ut))):
                if plate in rows:
                    continue
                s = heights.by_year(plate, night)
                if s in ("", "no answer") or "/" in s:
                    s = sites.place(plate)[0]
                    asked += 1
                    if asked % 25 == 0:
                        print(asked, "asked", flush=True)
                rows[plate] = s
    t = pd.Series(rows, name="site").rename_axis("plate").reset_index()
    t.to_csv(HERE/"plate-sites.csv", index=False, lineterminator="\n")
    print(asked, "asked", t.site.value_counts(dropna=False).to_dict())
    for name in ("pairs-tuning", "pairs-test"):
        q = pd.read_csv(HERE/f"{name}.csv")
        a, b = q.plate_a.map(rows), q.plate_b.map(rows)
        two = [{x, y} == {"Cambridge", "Oak Ridge"} for x, y in zip(a, b)]
        print(name, len(q), "pairs,", sum(two), "from two places,", q.kind[two].value_counts().to_dict(), "coverage %.0f" % (q.area_deg2*q.shared_minutes/60)[two].sum(),
              "nights", q.night[two].nunique(), q.night[two].min(), q.night[two].max())
