"""Which camera pairs give the most detectable flashes per download? A sample of each, from records: depth, exposure, shared field, file size."""
import re
import sys
import time

import numpy as np
import pandas as pd

import depth as D

FLASHES = ((10.9, 600), (10.6, 600), (10.0, 600), (10.6, 600), (7.1, 720), (7.9, 720), (9.1, 720), (11.9, 1800), (10.2, 1200), (10.4, 1200), (10.5, 1200))
RATE = 11/(121.28*1490.09/398)
EACH = 14
pd.set_option("display.width", 200)


def number(plate):
    s, n = re.match(r"D([a-z]+)(\d+)", plate).groups()
    return s, int(n)


def records(p):
    """Records of both plates of a pair at the middle of the shared field, with the service's magnitude limits."""
    ra = p.ra_a if abs(p.ra_a-p.ra_b) > 90 else (p.ra_a+p.ra_b)/2
    e = D.exposures(ra, (p.dec_a+p.dec_b)/2, min(p.start_a, p.start_b)-.02, max(p.start_a+p.seconds_a/86400, p.start_b+p.seconds_b/86400)+.02)
    out = {}
    for k in "ab":
        s, n = number(p["plate_"+k])
        m = e[(e.series == s) & (e.platenum.astype(int) == n)] if len(e) else e
        lim = pd.to_numeric(m.limMagAtlas, errors="coerce").fillna(pd.to_numeric(m.limMagApass, errors="coerce")) if len(m) else pd.Series(dtype=float)
        out["limit_"+k] = lim.max() if len(lim) else np.nan
        out["solutions_"+k] = m.solnum.nunique() if len(m) else 0
        out["wcs_"+k] = m.wcssource.iloc[0] if len(m) else ""
    return out


def share_seen(limit, seconds):
    """Part of Busko's flashes that would be brighter than the limit by half a magnitude."""
    v = np.array([a+2.5*np.log10(seconds/b) for a, b in FLASHES])
    return (v < limit-.5).mean()


if __name__ == "__main__":
    r = pd.read_csv(D.HERE/"data"/"all-pairs.csv")
    r = r[(r.share >= .7) & (r.hours >= .4)].copy()
    r["kind"] = [" + ".join(sorted(x)) for x in zip(r.camera_a.str[8:], r.camera_b.str[8:])]
    rows = []
    for kind in ("rh + rl", "bm + rh", "bm + rl", "ma + rl", "mc + md", "mc + rh", "md + rh", "ir + rh", "bm + ir", "b + mf", "b + rb", "mf + rb", "ax + rb", "bm + i", "ma + rh"):
        q = r[r.kind == kind]
        q = q[q.area > q.area.median()*.8]
        for _, p in q.sample(min(EACH, len(q)), random_state=3).iterrows():
            x = records(p)
            lim = min(x["limit_a"], x["limit_b"])
            rows.append({"kind": kind, "site": p.site, "area": p.area, "hours": p.hours, "limit": lim, "limit_a": x["limit_a"], "limit_b": x["limit_b"],
                         "both_solved": x["solutions_a"] == 1 and x["solutions_b"] == 1,
                         "seen": share_seen(lim, max(p.seconds_a, p.seconds_b)) if np.isfinite(lim) else 0})
            time.sleep(.5)
        print(kind, len(q), flush=True)
    t = pd.DataFrame(rows)
    t["flashes"] = RATE*t.area*t.hours*t.seen
    t.to_csv(D.HERE/"data"/"yield.csv", index=False)
    print(t.groupby("kind").agg(n=("limit", "size"), limit=("limit", "median"), low=("limit", "min"), area=("area", "median"), hours=("hours", "median"),
                                solved=("both_solved", "mean"), seen=("seen", "mean"), flashes=("flashes", "mean")).sort_values("flashes", ascending=False).round(2).to_string())
