"""Can shift.py find a real shift? Plant one from real stars, with position errors. Then try looser limits (added after the result)."""
import numpy as np
from scipy.spatial import cKDTree

import shift

rng = np.random.default_rng(1)
for plate in shift.TRANSIENTS:
    t, tm, xy, mag = shift.setup(plate)
    tree = cKDTree(xy)
    field = np.flatnonzero((np.hypot(*xy.T) < 3600) & (mag < 9.5))
    found = 0
    for _ in range(500):
        ids = rng.choice(field, 3, replace=False)
        r, a = rng.uniform(20, 3600), rng.uniform(0, 2*np.pi)
        fake = xy[ids]-[r*np.cos(a), r*np.sin(a)]+rng.normal(0, 1.5, (3, 2))
        found += any(set(m[1]) == set(ids) for m in shift.matches(fake, mag[ids]+1.5+rng.normal(0, .15, 3), xy, mag, tree))
    print(plate, "planted shifts recovered:", found, "of 500")
    n = 0
    for i in np.flatnonzero(np.hypot(*(xy-t[0]).T) < 2*3600):
        d = xy[i]-t[0]
        near = [tree.query(t[k]+d) for k in (1, 2)]
        if np.hypot(*d) > 10 and max(q[0] for q in near) < 15:
            n += 1
            print("   loose match", np.round(d, 1), [round(float(q[0]), 1) for q in near], np.round(mag[[i, near[0][1], near[1][1]]], 2))
    print("   without the magnitude rule, 15 arcsec, 2 degrees:", n)
