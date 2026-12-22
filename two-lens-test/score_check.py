"""How many real stars does the archive's own star-or-defect score reject? Known Gaia stars on the tuning plates.

A star counts if it is found in every scan of the plate, is of magnitude 10 to 14 and is not elongated. Rejected means a score of 0.9 or
less in at least one scan. "Edge" is the outer third of the half-width of the field.
"""
import numpy as np
import pandas as pd

import coincide as C

if __name__ == "__main__":
    rows = {}
    for p, half, (stars, g, _, _, (fa, _), (fb, _)) in C.load("tuning"):
        known = pd.DataFrame({"x": stars[:, 0], "y": stars[:, 1], "mag": g})
        for lens, plate, f in ((p.lens_a, p.plate_a, fa), (p.lens_b, p.plate_b, fb)):
            f = f[(f.warning < 8) & (f.elongation < C.ELONGATION)].reset_index(drop=True)
            i, j = C.close(f, known, C.R_PAIR)
            keep = (g[j] > 10) & (g[j] < 14)
            q = f.iloc[i[keep]]
            bad = (q.score <= .9).to_numpy()
            edge = np.hypot(q.x, q.y).to_numpy() > half*2/3
            rows[plate] = [lens, plate, len(q), round(100*bad.mean()), round(100*bad[edge].mean()) if edge.sum() > 50 else None]
    t = pd.DataFrame(rows.values(), columns=["lens", "plate", "stars", "rejected_percent", "rejected_percent_edge"]).sort_values(["lens", "plate"])
    t.to_csv(C.HERE/"results"/"score-check.csv", index=False, lineterminator="\n")
    print(t.to_string(index=False))
    print(t.groupby("lens")[["rejected_percent", "rejected_percent_edge"]].agg(["min", "median", "max", "count"]).to_string())
