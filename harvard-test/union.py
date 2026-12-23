"""Coverage of a list of pairs with each piece of sky and time counted once. Fields are taken as circles of the shared area."""
import sys

import numpy as np
import pandas as pd

from fetch import HERE


def once(t, n=60000, seed=2):
    """Square degrees times hours, from random directions and the union of the shared times at each."""
    rng = np.random.default_rng(seed)
    p = rng.normal(size=(n, 3))
    p /= np.linalg.norm(p, axis=1, keepdims=True)
    ra, dec = np.radians(t.ra), np.radians(t.dec)
    c = np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)], -1)
    radius = np.radians(np.sqrt(t.area_deg2/np.pi))
    start = (pd.to_datetime(t.start_ut)-pd.Timestamp("1900-01-01"))/pd.Timedelta(hours=1)
    spans = [[] for _ in range(n)]
    for k in range(len(t)):
        for i in np.flatnonzero(p@c[k] > np.cos(radius.iloc[k])):
            spans[i].append((start.iloc[k], start.iloc[k]+t.shared_minutes.iloc[k]/60))
    total = 0.
    for s in spans:
        end = -np.inf
        for a, b in sorted(s):
            total += max(0, b-max(a, end))
            end = max(end, b)
    return total*41253/n


if __name__ == "__main__":
    for name in ("tuning", "test"):
        t = pd.read_csv(HERE/f"pairs-{name}.csv")
        both = (t.area_deg2*t.shared_minutes/60).sum()
        single = once(t)
        print(name, "summed over pairs %.0f, each piece once %.0f, share %.2f" % (both, single, single/both))
