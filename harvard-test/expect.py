"""How many flashes like Busko's would the pairs show, after losses? python expect.py tuning | test

Busko's 11 flashes, their rate and the fading with exposure are taken from two-lens-test/expect.py.
A flash seen by three cameras makes several pairs, so the sum over pairs is larger than the number of flashes.
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2

from fetch import HERE, listed

sys.path.append(str(HERE.parent/"two-lens-test"))
import importlib.util  # noqa: E402

_s = importlib.util.spec_from_file_location("lippert_expect", HERE.parent/"two-lens-test"/"expect.py")
_m = importlib.util.module_from_spec(_s)
_s.loader.exec_module(_m)
FLASHES, RATE = _m.FLASHES, _m.RATE


def share(e, minutes, limit):
    """Mean over the flashes of the share that both plates of a pair would show."""
    e = e[e.stars >= 5]
    if len(e) < 3:
        return 0.
    m = np.array([v+2.5*np.log10(minutes*60/t) for v, t in FLASHES])
    return np.where(m < limit, np.interp(m, e.g, e.both/e.stars*e.open), 0).mean()


if __name__ == "__main__":
    name = sys.argv[1]
    rows = pd.read_csv(HERE/"results"/f"{name}-pairs.csv")
    rows = rows[rows.left_out.isna()].set_index("pair")
    pairs = pd.read_csv(listed(name)).set_index("pair")
    eff = dict(list(pd.read_csv(HERE/"results"/f"{name}-efficiency.csv").groupby("pair")))
    rows["share"] = [share(eff[p], max(pairs.minutes_a[p], pairs.minutes_b[p]), rows.limit[p]) for p in rows.index]
    rows["coverage"] = rows.area*rows.hours
    rows["flashes"] = RATE*rows.coverage*rows.share
    t = rows.groupby("kind").agg(pairs=("area", "size"), coverage=("coverage", "sum"), share=("share", "median"), flashes=("flashes", "sum"), points=("points", "sum"), chance=("chance", "sum"))
    print(t.assign(per_pair=t.flashes/t.pairs).round(2).to_string())
    total = rows.flashes.sum()
    print("expected at Busko's rate: %.1f over pairs" % total)
    for n in (0, 1, 3):
        print("if %d stay unexplained: below %.1f%% of Busko's rate (95%%), if pairs were independent" % (n, 100*chi2.ppf(.95, 2*n+2)/2/total))
