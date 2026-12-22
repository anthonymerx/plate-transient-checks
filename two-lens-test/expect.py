"""How many flashes like Busko's would a list of pairs hold, after losses?

The 11 flashes (arXiv 2606.08319v4, Table 3) have magnitudes measured against stars on plates exposed 600 to 1800 s. A flash is
short, so on a longer exposure it equals a fainter star, by 2.5 log10 of the ratio of exposures. That ignores the
reciprocity failure of the emulsion, which would make flashes look brighter, so the estimate is cautious.
Rate: 11 flashes in 121.28 h on plates of 1490.09/398 square degrees each.
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2

import coincide as C

FLASHES = ((10.9, 600), (10.6, 600), (10.0, 600), (10.6, 600), (7.1, 720), (7.9, 720), (9.1, 720), (11.9, 1800),
           (10.2, 1200), (10.4, 1200), (10.5, 1200))     # magnitude and exposure in seconds
RATE = 11/(121.28*1490.09/398)       # per square degree and hour


def detectable(eff, exposure, flashes, limit):
    """Mean over the flashes of the fraction recovered on both plates of one pair."""
    e = eff[eff.stars > 0]
    m = np.array([v+2.5*np.log10(exposure/t) for v, t in flashes])
    f = np.interp(m, e.g, e.both/e.stars)
    return np.where(m < limit, f, 0).mean()


if __name__ == "__main__":
    name = sys.argv[1]
    rows = pd.read_csv(C.HERE/"results"/f"{name}-pairs.csv").set_index("pair")
    eff = pd.read_csv(C.HERE/"results"/f"{name}-efficiency.csv")
    pairs = pd.read_csv(C.HERE/f"pairs-{name}.csv").set_index("pair")
    total = 0.
    for pair, e in eff.groupby("pair"):
        r = rows.loc[pair]
        f = detectable(e, pairs.loc[pair].shared_seconds, FLASHES, r.limit)*r.free
        total += RATE*r.area*r.hours*f
        print(pair, "to magnitude %.2f, area %.0f, hours %.2f, recovered share %.2f, expected flashes %.1f, points %d, chance %.2f" %
              (r.limit, r.area, r.hours, f, RATE*r.area*r.hours*f, r.coincidences, r.chance))
    found = int(rows.coincidences.sum())
    print("rate %.4f per sq deg h, expected in all %.1f" % (RATE, total))
    print("bright coincidences before vetting %d, by chance %.2f, spots on one plate only %d" %
          (found, rows.chance.sum(), rows.single_a.sum()+rows.single_b.sum()-2*found))
    for n in range(4):
        print("if %d stay unexplained, the rate is below %.0f%% of Busko's (95%%)" % (n, 100*chi2.ppf(.95, 2*n+2)/2/total))
