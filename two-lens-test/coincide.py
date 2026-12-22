"""Points seen through both lenses that are not known stars. The steps and numbers are explained in PLAN.md.

python coincide.py tuning | test
python coincide.py tuning wrong      plates of different nights, as a control
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
R_SCAN = 2.5        # arcsec, one feature in the two scans of a plate
R_STAR = 6.0        # arcsec, a detection this close to a Gaia star is that star
R_PAIR = 5.0        # arcsec, one point through both lenses
BRIGHT, WIDER, WIDEST = 11., 3., 15.    # above this magnitude the last three radii grow by 3 arcsec per magnitude, to at most 15
HALO = ((4, 400), (6, 200), (8, 100), (10, 50), (12, 25))    # no candidates this close (arcsec) to a star brighter than this
R_STILL = 15.0      # arcsec, the same for stars whose motion Gaia did not measure: they can have moved this far in a century
R_GALAXY = 15.0     # arcsec, or the galaxy's own radius if larger
MAG_GAP = 1.5       # magnitudes, largest difference between the lenses
LIMITS = np.arange(14., 9.9, -.25)     # the count is made on points brighter than the first of these at which chance is negligible
QUIET = .1          # that is, at most this many chance points per pair. The shifted plates decide, not the points found
ELONGATION = 2.5    # longer images are trails
SCORE = -1.         # the archive's own star or defect score is not used: it rejects half the stars on the Petzval plates
EDGE = 8            # outermost of the archive's nine rings that is used
OFFSETS = [(d*np.cos(a), d*np.sin(a)) for d in (120, 240, 360) for a in np.arange(8)*np.pi/4]


def tangent(ra, dec, ra0, dec0):
    """Gnomonic projection in arcseconds. Points more than 60 degrees away become NaN."""
    ra, dec, ra0, dec0 = (np.radians(np.asarray(v, float)) for v in (ra, dec, ra0, dec0))
    c = np.sin(dec0)*np.sin(dec)+np.cos(dec0)*np.cos(dec)*np.cos(ra-ra0)
    c = np.where(c > .5, c, np.nan)
    x = np.cos(dec)*np.sin(ra-ra0)/c
    y = (np.cos(dec0)*np.sin(dec)-np.sin(dec0)*np.cos(dec)*np.cos(ra-ra0))/c
    return np.stack([x, y], -1)*206264.806


def mutual(a, b, radius):
    """Index pairs that are each other's nearest neighbour within the radius."""
    if not len(a) or not len(b):
        return np.empty(0, int), np.empty(0, int)
    d, j = cKDTree(b).query(a, distance_upper_bound=radius)
    i = np.flatnonzero(np.isfinite(d))
    back = cKDTree(a).query(b[j[i]])[1]
    i = i[back == i]
    return i, j[i]


def reach(radius, mag):
    """Images of bright stars are large and their centres less certain."""
    return np.minimum(radius+WIDER*np.maximum(BRIGHT-np.asarray(mag, float), 0), max(WIDEST, radius))


def terms(xy, half, degree):
    x, y = (xy/half).T
    return np.stack([x**p*y**q for p in range(degree+1) for q in range(degree+1-p)], 1)


def coarse(xy, bright, stars, half):
    """Rough offset of a scan, area by area. The archive's positions for some scans are off by up to an arcminute.

    In each square of two degrees, the true offset is the one that many pairs of a detection and a star have in common.
    """
    pick = bright[:3000]
    where, shift = [], []
    tree = cKDTree(stars)
    cell = np.floor(xy[pick]/7200).astype(int)
    for c in np.unique(cell, axis=0):
        p = xy[pick][(cell == c).all(1)]
        near = tree.query_ball_point(p, 100)
        gap = np.concatenate([stars[n]-q for q, n in zip(p, near)]) if len(p) >= 25 else np.empty((0, 2))
        if len(gap) < 15:
            continue
        h, ex, ey = np.histogram2d(*gap.T, bins=25, range=[[-100, 100]]*2)
        h = sum(np.roll(h, s, (0, 1)) for s in ((0, 0), (0, 1), (1, 0), (1, 1)))       # squares of 16 arcsec
        k = np.unravel_index(h.argmax(), h.shape)
        middle = np.array([ex[k[0]], ey[k[1]]])
        if h[k] < max(12, 5*np.sqrt(h.mean())+h.mean()):
            continue
        close_by = np.abs(gap-middle).max(1) < 12
        where.append(p.mean(0))
        shift.append(np.median(gap[close_by], 0))
    if len(shift) < 4:
        return xy
    where, shift = np.array(where), np.array(shift)
    keep = np.ones(len(shift), bool)
    for _ in range(4):
        coef = np.linalg.lstsq(terms(where[keep], half, 1), shift[keep], rcond=None)[0]
        miss = np.hypot(*(shift-terms(where, half, 1)@coef).T)
        keep = miss < max(2.5*np.median(miss[keep]), 6)
        if keep.sum() < 4:
            return xy
    return xy+terms(xy, half, 1)@coef


def register(xy, bright, stars, half):
    """Move a scan's positions onto Gaia, using the scan's bright detections. Returns positions and the scatter left."""
    out = coarse(xy, bright, stars, half)
    for radius, degree in ((25, 1), (15, 3), (10, 5), (8, 5)):
        i, j = mutual(out[bright], stars, radius)
        if len(i) < 60:
            return None, np.nan
        here, gap = out[bright][i], stars[j]-out[bright][i]
        keep = np.ones(len(i), bool)
        for _ in range(5):
            coef = np.linalg.lstsq(terms(here[keep], half, degree), gap[keep], rcond=None)[0]
            miss = np.hypot(*(gap-terms(here, half, degree)@coef).T)
            keep = miss < max(3*np.median(miss[keep]), 1.)
        out = out+terms(out, half, degree)@coef
    # What the polynomial leaves, from the 25 nearest matched stars.
    i, j = mutual(out[bright], stars, 6)
    here, gap = out[bright][i], stars[j]-out[bright][i]
    tree = cKDTree(here)
    near = tree.query(here, 26)[1][:, 1:]
    scatter = np.median(np.hypot(*(gap-np.median(gap[near], 1)).T))
    return out+np.median(gap[tree.query(out, 25)[1]], 1), scatter


def magnitudes(size, i, g_of_i):
    """Gaia G as a smooth function of a detection's flux, from matched stars.

    Only flux ranges where at least half of all detections are stars set the scale. Below them most detections are specks, and the few
    that lie on a star by accident say nothing about brightness. There the scale goes on as a straight line.
    """
    g = np.full(len(size), np.nan)
    g[i] = g_of_i
    order = np.argsort(-size)       # from the brightest on
    s, g = size[order], g[order]
    knots = np.unique(np.round(np.geomspace(20, len(s), 60)).astype(int))
    a, b = [], []
    for p, q in zip(np.append(0, knots[:-1]), knots):
        star = np.isfinite(g[p:q])
        if star.mean() < .5:
            continue
        a.append(np.median(s[p:q][star]))
        b.append(np.median(g[p:q][star]))
    if len(a) < 5:
        return np.full(len(size), np.nan)
    a, b = np.array(a), np.maximum.accumulate(b)
    faint = a < np.quantile(a, .5)
    slope = min(np.polyfit(a[faint], b[faint], 1)[0], -1.)     # at least one magnitude for a factor of ten in flux
    return np.where(size < a[-1], b[-1]+slope*(size-a[-1]), np.interp(size, a[::-1], b[::-1]))


def close(a, b, radius, shift=(0, 0)):
    """Rows of a and b at one place, within a radius that depends on brightness."""
    p, q = a[["x", "y"]].to_numpy(), b[["x", "y"]].to_numpy()+shift
    i, j = mutual(p, q, WIDEST)
    near = np.hypot(*(p[i]-q[j]).T) < reach(radius, np.minimum(a.mag.to_numpy()[i], b.mag.to_numpy()[j]))
    return i[near], j[near]


def features(t, stars, g, centre, half):
    """One row per feature that is in every scan of the plate, with position, magnitude and quality."""
    scans, scatter = [], []
    for _, s in t.groupby("run"):
        xy = tangent(s.ra_icrs, s.dec_icrs, *centre)
        ok = np.isfinite(xy).all(1) & (s.flag_clean == 1).to_numpy() & (s.annular_bin <= EDGE).to_numpy() & (np.abs(xy) < half).all(1)
        s, xy = s[ok].reset_index(drop=True), xy[ok]
        size = np.log10(np.maximum(s.isoarea*s.flux_max, 1)).to_numpy()
        good = (s.model_prediction > .9).to_numpy() & (s.sextractor_flags < 4).to_numpy()
        bright = np.flatnonzero(good)[np.argsort(-size[good])][:6000]
        if len(bright) < 60:
            return None, [np.nan]
        box = np.flatnonzero(((stars > xy[bright].min(0)-120) & (stars < xy[bright].max(0)+120)).all(1))
        ref = box[np.argsort(g[box])[:int(1.5*len(bright))]]
        xy, rms = register(xy, bright, stars[ref], half)
        if xy is None:
            return None, [np.nan]
        i, j = mutual(xy, stars, 3)
        scans.append(pd.DataFrame({"x": xy[:, 0], "y": xy[:, 1], "mag": magnitudes(size, i, g[j]), "score": s.model_prediction,
                                   "warning": s.sextractor_flags, "elongation": s.elongation, "radius": s.flux_radius, "id": s.source_id}))
        scatter.append(rms)
    a = scans[0]
    for b in scans[1:]:
        i, j = close(a, b, R_SCAN)
        a, b = a.iloc[i].reset_index(drop=True), b.iloc[j].reset_index(drop=True)
        a = a.assign(x=(a.x+b.x)/2, y=(a.y+b.y)/2, mag=(a.mag+b.mag)/2, score=np.minimum(a.score, b.score),
                     warning=a.warning | b.warning, elongation=(a.elongation+b.elongation)/2, radius=(a.radius+b.radius)/2)
    return a.assign(scans=len(scans)), scatter


def star_like(f):
    return (f.score > SCORE) & (f.warning < 4) & (f.elongation < ELONGATION)


def masked(xy, stars, g, galaxies=None, mag=99., still=None):
    """True where a point cannot be told from a known star or galaxy, or lies in the halo of a bright star."""
    out = cKDTree(stars).query(xy)[0] < reach(R_STAR, mag)
    if still is not None and still.any():
        out |= cKDTree(stars[still]).query(xy)[0] < R_STILL
    for limit, radius in HALO:
        s = stars[g < limit]
        if len(s):
            out |= np.isfinite(cKDTree(s).query(xy, distance_upper_bound=radius)[0])
    if galaxies is not None and len(galaxies):
        place, size = galaxies[:, :2], np.maximum(galaxies[:, 2], R_GALAXY)
        for x, y, r in np.column_stack([place, size])[size > 60]:
            out |= np.hypot(xy[:, 0]-x, xy[:, 1]-y) < r
        place, size = place[size <= 60], size[size <= 60]
        if len(place):
            d, k = cKDTree(place).query(xy, k=min(3, len(place)))
            out |= (d.reshape(len(xy), -1) < size[k].reshape(len(xy), -1)).any(1)
    return out


def both(a, b, shift=(0, 0)):
    """Rows of a and b at one place and of like brightness."""
    i, j = close(a, b, R_PAIR, shift)
    same = np.abs(a.mag.to_numpy()[i]-b.mag.to_numpy()[j]) < MAG_GAP
    return i[same], j[same]


def bumped(point, mag, plates, stars, g):
    """Share of bright stars with a second image displaced like this point, on the plate where fewer have one.

    Both lenses sit on one mount. If it was knocked during the exposure, bright stars leave second images at the same place on both
    plates, and two lenses cannot tell those from a flash. But then many stars are displaced by the same amount.
    """
    trees = [cKDTree(f[["x", "y"]].to_numpy()) for f in plates]
    gap = np.hypot(*(stars-point).T)
    best = 0.
    for s in np.flatnonzero((gap < 1800) & (gap > 8) & (g < mag-.3)):
        others = np.flatnonzero((gap < 7200) & (g < g[s]+.3))
        others = others[others != s]
        others = others[np.argsort(gap[others])[:12]]
        if len(others) < 4:
            continue
        place = stars[others]+point-stars[s]
        best = max(best, min(np.isfinite(t.query(place, distance_upper_bound=8)[0]).mean() for t in trees))
    return best


def shared(fa, fb, half):
    """The field covered by both plates, as cells of 15 arcminutes that hold star-like detections on both."""
    n = int(np.ceil(half/900))
    cells = []
    for f in (fa, fb):
        h = np.zeros((2*n, 2*n), bool)
        k = np.floor(f[["x", "y"]].to_numpy()/900).astype(int)+n
        h[tuple(k[((k >= 0) & (k < 2*n)).all(1)].T)] = True
        cells.append(h)
    good = cells[0] & cells[1]

    def inside(xy):
        k = np.floor(np.asarray(xy)/900).astype(int)+n
        ok = ((k >= 0) & (k < 2*n)).all(1)
        ok[ok] = good[tuple(k[ok].T)]
        return ok
    return inside, good.sum()/16.


def measure(ta, tb, gaia, galaxies, centre, half):
    """Known objects in the tangent plane, and the features of both plates."""
    stars, g = tangent(gaia.ra, gaia.dec, *centre), gaia.g.to_numpy(float)
    ok = np.isfinite(stars).all(1)
    stars, g = stars[ok], g[ok]
    still = ~gaia.moved.to_numpy(bool)[ok] if "moved" in gaia else np.zeros(len(g), bool)
    if galaxies is not None:
        galaxies = np.column_stack([tangent(galaxies.ra, galaxies.dec, *centre), galaxies["size"]])
        galaxies = galaxies[np.isfinite(galaxies).all(1)]
    return stars, g, still, galaxies, features(ta, stars, g, centre, half), features(tb, stars, g, centre, half)


def run(pair, measured, half):
    """All numbers for one pair of plates."""
    stars, g, still, galaxies, (fa, ra), (fb, rb) = measured
    row = {"pair": pair, "scatter_a": np.max(ra), "scatter_b": np.max(rb)}
    if fa is None or fb is None:
        return row, None, None
    fa, fb = fa[star_like(fa)], fb[star_like(fb)]
    inside, area = shared(fa, fb, half)
    fa, fb = (f[inside(f[["x", "y"]])].reset_index(drop=True) for f in (fa, fb))
    ua, ub = (f[~masked(f[["x", "y"]].to_numpy(), stars, g, galaxies, f.mag, still)].reset_index(drop=True) for f in (fa, fb))
    i, j = both(ua, ub)
    shifted = [both(ua, ub, s) for s in OFFSETS]
    level = np.concatenate([(ua.mag.to_numpy()[p]+ub.mag.to_numpy()[q])/2 for p, q in shifted])
    limit = next((v for v in LIMITS if (level < v).sum()/len(OFFSETS) <= QUIET), LIMITS[-1])
    hits = pd.concat([ua.iloc[i].reset_index(drop=True).add_suffix("_a"), ub.iloc[j].reset_index(drop=True).add_suffix("_b")], axis=1)
    hits.insert(0, "pair", pair)
    bright = ((hits.mag_a+hits.mag_b)/2 < limit).to_numpy()
    hits["counted"] = bright
    hits["bumped"] = [bumped(np.array([(h.x_a+h.x_b)/2, (h.y_a+h.y_b)/2]), min(h.mag_a, h.mag_b), (ua, ub), stars, g) if k else np.nan
                      for h, k in zip(hits.itertuples(), bright)]
    # Efficiency. Known stars stand in for flashes: found on both plates with like brightness, by magnitude.
    in_field = inside(stars)
    free = np.random.default_rng(1).uniform(-half, half, (40000, 2))
    free = 1-masked(free[inside(free)], stars, g, galaxies, still=still).mean()
    on = []
    for f in (fa, fb):
        k, s = close(f, pd.DataFrame({"x": stars[:, 0], "y": stars[:, 1], "mag": g}), R_PAIR)
        m = np.full(len(stars), np.nan)
        m[s] = f.mag.to_numpy()[k]
        on.append(m)
    bins = np.arange(6, 17.1, .5)

    def count(which):
        return np.histogram(g[in_field & which], bins)[0]
    eff = pd.DataFrame({"pair": pair, "g": bins[:-1]+.25, "stars": count(True), "a": count(np.isfinite(on[0])),
                        "b": count(np.isfinite(on[1])), "both": count(np.abs(on[0]-on[1]) < MAG_GAP)})
    row |= {"area": area, "free": free, "features_a": len(fa), "features_b": len(fb), "unknown_a": len(ua), "unknown_b": len(ub),
            "limit": limit, "single_a": int((ua.mag < limit).sum()), "single_b": int((ub.mag < limit).sum()),
            "coincidences": int(bright.sum()), "chance": (level < limit).sum()/len(OFFSETS),
            "coincidences_faint_too": len(i), "chance_faint_too": len(level)/len(OFFSETS)}
    return row, hits, eff


def load(name):
    """The pairs of a list whose files are all there, measured."""
    import fetch_gaia as known
    import fetch_sources as archive
    archive.check_lock(name)
    pairs = pd.read_csv(HERE/f"pairs-{name}.csv")
    where = pd.read_csv(HERE/"data"/"solutions.csv").query("solution_num == 1").groupby("plate_id")[["ra_icrs", "dec_icrs", "fov1", "fov2"]].first()
    for p in pairs.itertuples():
        files = archive.path_of(p.plate_a), archive.path_of(p.plate_b), known.path_of(p.pair), known.galaxies_of(p.pair)
        if not all(f.exists() for f in files):
            print(p.pair, "not downloaded yet")
            continue
        a, b = where.loc[p.plate_a], where.loc[p.plate_b]
        small = b if b.fov1 < a.fov1 else a
        half = max(small.fov1, small.fov2)*1800
        yield p, half, measure(archive.load(p.plate_a), archive.load(p.plate_b), known.load(p.pair), known.load(p.pair, known.galaxies_of),
                               (small.ra_icrs, small.dec_icrs), half)


def wrong(name):
    """The same count for plates of one field taken on different nights. No flash can be on both."""
    import fetch_gaia as known
    import fetch_sources as archive
    archive.check_lock(name)
    where = pd.read_csv(HERE/"data"/"solutions.csv").query("solution_num == 1").groupby("plate_id")[["ra_icrs", "dec_icrs", "fov1", "fov2"]].first()
    pairs = pd.read_csv(HERE/f"pairs-{name}.csv").set_index("pair")
    rows, hits = [], []
    for w in pd.read_csv(HERE/f"wrong-nights-{name}.csv").itertuples():
        files = archive.path_of(w.plate_a), archive.path_of(w.plate_b), known.path_of(w.field_of), known.galaxies_of(w.field_of)
        if not all(f.exists() for f in files):
            continue
        a, b = (where.loc[p] for p in pairs.loc[w.field_of, ["plate_a", "plate_b"]])
        small = b if b.fov1 < a.fov1 else a
        half = max(small.fov1, small.fov2)*1800
        measured = measure(archive.load(w.plate_a), archive.load(w.plate_b), known.load(w.field_of), known.load(w.field_of, known.galaxies_of),
                           (small.ra_icrs, small.dec_icrs), half)
        r, h, _ = run(f"{w.plate_a}x{w.plate_b}", measured, half)
        rows.append(r)
        if h is not None:
            hits.append(h[h.counted])
        print({k: round(float(v), 2) if isinstance(v, (float, np.floating)) else v for k, v in r.items()}, flush=True)
    if rows:
        pd.DataFrame(rows).round(3).to_csv(HERE/"results"/f"{name}-wrong-nights.csv", index=False, lineterminator="\n")
        pd.concat(hits).round(3).to_csv(HERE/"results"/f"{name}-wrong-nights-points.csv", index=False, lineterminator="\n")


def main(name):
    rows, hits, eff = [], [], []
    for p, half, measured in load(name):
        r, h, e = run(p.pair, measured, half)
        rows.append(r | {"hours": p.shared_seconds/3600})
        if h is not None:
            hits.append(h)
            eff.append(e)
        print({k: round(float(v), 2) if isinstance(v, (float, np.floating)) else v for k, v in rows[-1].items()}, flush=True)
    out = HERE/"results"
    out.mkdir(exist_ok=True)
    pd.DataFrame(rows).round(3).to_csv(out/f"{name}-pairs.csv", index=False, lineterminator="\n")
    if hits:
        pd.concat(hits).round(3).to_csv(out/f"{name}-coincidences.csv", index=False, lineterminator="\n")
        pd.concat(eff).to_csv(out/f"{name}-efficiency.csv", index=False, lineterminator="\n")


if __name__ == "__main__":
    (wrong if sys.argv[2:] == ["wrong"] else main)(sys.argv[1])
