"""Points on both plates of a pair that are brighter than all known light at their place.

python match.py tuning | test
"""
import pickle
import sys
from multiprocessing import get_context
from types import SimpleNamespace as Row

import numpy as np
import pandas as pd
from scipy.optimize import isotonic_regression
from scipy.spatial import cKDTree

import detect as D
import heights
import known
from detect import C
from fetch import HERE, check_lock, listed

R_STAR = 1.3        # pixels, a spot this close to a star is used to place and scale the plate
HELD = 3.           # pixels, the largest correction of Harvard's positions that is trusted
R_KNOWN = 1.6       # pixels, known stars this close add up to the light that is expected
EXCESS = 1.5        # magnitudes, a candidate must be this much brighter than the known light: four times as bright
R_PAIR = 1.4        # pixels of the coarser plate, one point on both plates
COMPACT = .6        # share of a spot's light that stands out from the ring around it; 95% of lone stars to magnitude 11 have more
DEEP = 13.          # unexplained spots to this magnitude are kept to see what is there on other nights
CROWD, NEAR = 3, 12 # this many unexplained spots within so many pixels of each other are ink or damage, not flashes
MAG_GAP = 2.        # magnitudes, the scale is good to about 0.7 on each plate
LIMITS = np.arange(12., 6.9, -.25)      # brighter limits are tried until chance is negligible
QUIET = .1
TURNS, SHIFT_QUIET = (45, 90, 135, 225, 270, 315), .25     # degrees, and the mean number of shifted matches that chance may give in a pair
HALO = ((3, 14), (5, 8), (7, 4))        # pixels around stars brighter than this
OFFSETS = [(r*np.cos(a), r*np.sin(a)) for r in (12, 20, 28) for a in np.arange(8)*np.pi/4]      # pixels


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)], -1)


def radec(v):
    return np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360, np.degrees(np.arcsin(np.clip(v[..., 2]/np.linalg.norm(v, axis=-1), -1, 1)))


def untangent(xy, ra0, dec0):
    x, y = np.radians(np.asarray(xy)/3600).T
    ra0, dec0 = np.radians([ra0, dec0])
    d = np.cos(dec0)-y*np.sin(dec0)
    return np.degrees(ra0+np.arctan2(x, d)) % 360, np.degrees(np.arctan2(np.sin(dec0)+y*np.cos(dec0), np.hypot(x, d)))


class Stars:
    """Stars with blue magnitudes, moved to a year on demand."""

    def __init__(self, place=None, motion=None, blue=None):
        data = HERE/"data"
        place = np.load(data/"stars-place.npy") if place is None else place
        motion = np.load(data/"stars-motion.npy") if motion is None else motion
        self.g = (np.load(data/"stars-blue.npy") if blue is None else blue).astype(float)
        self.ra, self.dec = place.T
        self.pmra, self.pmdec = np.nan_to_num(motion).T
        self.v = unit(self.ra, self.dec)
        self.tree = cKDTree(self.v)

    def around(self, v, degrees, year):
        k = np.array(self.tree.query_ball_point(v, 2*np.sin(np.radians(degrees)/2)))
        dt = (year-2016)/3.6e6
        dec = self.dec[k]+self.pmdec[k]*dt
        return (self.ra[k]+self.pmra[k]*dt/np.cos(np.radians(dec))) % 360, dec, self.g[k]


def chord(arcsec):
    return 2*np.sin(np.radians(arcsec/3600)/2)


def light(v, stars, g, arcsec):
    """Magnitude of all known stars within a distance of each direction, taken together. 99 where there is none."""
    near = cKDTree(stars).query_ball_point(v, chord(arcsec))
    flux = 10**(-.4*g)
    total = np.array([flux[n].sum() if n else 0. for n in near])
    return np.where(total > 0, -2.5*np.log10(np.maximum(total, 1e-12)), 99.)


def brightness(size, expected, place):
    """Magnitude of each spot from its flux. The scale is the median known light of spots of like flux, with a smooth change across the plate."""
    order = np.argsort(-size)
    s, e = size[order], expected[order]
    knots = np.unique(np.round(np.geomspace(12, len(s), 60)).astype(int))
    a = np.array([np.median(s[p:q]) for p, q in zip(np.append(0, knots[:-1]), knots)])
    b = np.array([np.median(e[p:q]) for p, q in zip(np.append(0, knots[:-1]), knots)])
    ok = b < 90         # the brightest marks can be ink or the edge of the plate, with no star under them
    if ok.sum() < 5:
        return np.full(len(size), np.nan), np.nan
    b = isotonic_regression(b[ok], weights=np.diff(np.append(0, knots))[ok]**.5).x
    mag = np.interp(size, a[ok][::-1], b[::-1])
    use = (expected > 7) & (expected < 12.5)
    for _ in range(4):
        gap = mag-expected
        if use.sum() < 60:
            break
        coef = np.linalg.lstsq(C.terms(place[use], 1, 3), gap[use], rcond=None)[0]
        mag = mag-C.terms(np.clip(place, -1.2, 1.2), 1, 3)@coef
        gap = mag-expected
        use = (expected > 7) & (expected < 12.5) & (np.abs(gap) < 2)
    return mag, 1.4826*np.median(np.abs(gap[use]-np.median(gap[use]))) if use.any() else np.nan


def plate(name, stars, year):
    """Spots of one plate on the sky with Gaia-like magnitudes, or a reason why not."""
    if not D.paths(name)[0].exists():
        return "no scan"
    if not D.clock_ok(name):
        return "clock or several exposures"
    w = D.sky(name)
    if w is None:
        return "several plate solutions"
    d = D.image(name)
    s = D.spots(d)
    pixel = np.sqrt(abs(np.linalg.det(w.wcs.cd)))*3600
    ny, nx = d.shape
    ra0, dec0 = (float(v) for v in w.all_pix2world(nx/2, ny/2, 1))
    ra, dec = w.all_pix2world(s[:, 0], s[:, 1], 1)
    xy = C.tangent(ra, dec, ra0, dec0)
    ok = np.isfinite(xy).all(1)
    s, xy = s[ok], xy[ok]
    reach = np.degrees(np.arctan(np.radians(np.hypot(nx, ny)/2*pixel/3600)))+1
    sra, sdec, g = stars.around(unit(ra0, dec0), reach, year)
    known = C.tangent(sra, sdec, ra0, dec0)
    half = max(nx, ny)*pixel/2
    bright = np.argsort(-s[:, 3])[:3000]
    ref = known[np.argsort(g)[:6000]]
    before = xy
    for radius, degree in ((4, 1), (3, 2), (2, 3), (1.5, 3)):
        i, j = C.mutual(xy[bright], ref, radius*pixel)
        if len(i) < 60:
            return "no fit to the stars"
        here, gap = xy[bright][i], ref[j]-xy[bright][i]
        keep = np.ones(len(i), bool)
        for _ in range(4):
            coef = np.linalg.lstsq(C.terms(here[keep], half, degree), gap[keep], rcond=None)[0]
            miss = np.hypot(*(gap-C.terms(here, half, degree)@coef).T)
            keep = miss < max(3*np.median(miss[keep]), .1*pixel)
        xy = xy+C.terms(xy, half, degree)@coef
    # Far from the stars that set it, the fit can run away. Spots it moves by more than a few pixels are not used.
    held = np.hypot(*(xy-before).T) < HELD*pixel
    s, xy = s[held], xy[held]
    v = unit(*untangent(xy, ra0, dec0))
    stars_v = unit(sra, sdec)
    mag, spread = brightness(np.log10(np.maximum(s[:, 3], 1)), light(v, stars_v, g, R_STAR*pixel), xy/half)
    if not np.isfinite(mag).any():
        return "no brightness scale"
    return {"v": v, "mag": mag, "height": s[:, 2], "width": s[:, 4], "px": s[:, 0], "py": s[:, 1], "pixel": pixel, "scatter": float(np.median(miss[keep])/pixel),
            "spread": spread, "known": stars_v, "g": g, "centre": unit(ra0, dec0), "matched": len(i), "shape": d.shape, "wcs": w}


def unknown(p, pixel):
    """Spots brighter by EXCESS than all known stars nearby together, and outside the halos of very bright stars."""
    ok = (p["mag"] < light(p["v"], p["known"], p["g"], R_KNOWN*pixel)-EXCESS) & (p["width"] > COMPACT)
    return ok & clear(p["v"], p, pixel)


def alone(k, p):
    """Leaves out spots with bright unexplained spots around them, as handwriting makes them. Faint specks do not count."""
    if not len(k):
        return k
    xy = np.column_stack([p["px"], p["py"]])
    bright = k[p["mag"][k] < LIMITS[0]]
    if not len(bright):
        return k
    tree = cKDTree(xy[bright])
    others = np.array([len(n) for n in tree.query_ball_point(xy[k], NEAR)])-(p["mag"][k] < LIMITS[0])
    return k[others < CROWD-1]


def uncrowded(v, p, u):
    """Directions where one more spot would not be taken for handwriting."""
    s = u & (p["mag"] < LIMITS[0])
    if s.sum() < CROWD-1:
        return np.ones(len(v), bool)
    return np.array([len(n) for n in cKDTree(p["v"][s]).query_ball_point(v, chord(NEAR*p["pixel"]))]) < CROWD-1


def clear(v, p, pixel):
    """Directions outside the halos of very bright stars."""
    ok = np.ones(len(v), bool)
    for limit, radius in HALO:
        s = p["known"][p["g"] < limit]
        if len(s):
            ok &= cKDTree(s).query(v)[0] > chord(radius*pixel)
    return ok


def correction(p, k, ra, dec):
    """Arcseconds east and north from Harvard's own position of a spot to ours, for the sharp cutouts."""
    out = np.zeros((len(k), 2))
    for n, i in enumerate(k):
        theirs = [float(x) for x in p["wcs"].all_pix2world(p["px"][i], p["py"][i], 1)]
        ours = radec(p["v"][i])
        out[n] = (C.tangent(np.array([ours[0]]), np.array([ours[1]]), ra[n], dec[n])-C.tangent(np.array([theirs[0]]), np.array([theirs[1]]), ra[n], dec[n]))[0]
    return out


def shifted(q, a, b, ka, kb, i, j, pixel):
    """For plates from two places: spots that a light at a finite distance would leave, and the same with the shift reversed."""
    places = heights.site(q.plate_a, q.start_ut), heights.site(q.plate_b, q.start_ut)
    if places not in (("Cambridge", "Oak Ridge"), ("Oak Ridge", "Cambridge")):
        return {}, None
    used_a, used_b = np.isin(np.arange(len(ka)), i), np.isin(np.arange(len(kb)), j)
    ka, kb = ka[~used_a], kb[~used_b]
    ka, kb = (k[[not known.nebula(p["v"][i], pixel) and not known.variable(p["v"][i], p["mag"][i], pixel) for i in k]] if len(k) else k for k, p in ((ka, a), (kb, b)))
    start = (pd.Timestamp(q.start_ut)-pd.Timestamp("1858-11-17"))/pd.Timedelta(days=1)
    out = {}
    for name, turn in (("real", 0), ("reversed", 180), *((t, t) for t in TURNS)):
        f = heights.search(a, b, ka, kb, *places, start, q.shared_minutes, pixel, turn)
        out[name] = pd.DataFrame([(ka[x], kb[y], d, (a["mag"][ka[x]]+b["mag"][kb[y]])/2) for x, y, d in f], columns=["a", "b", "km", "mag"])
    limit = next((v for v in LIMITS if sum((out[t].mag < v).sum() for t in TURNS) <= SHIFT_QUIET*len(TURNS)), LIMITS[-1])
    r = out["real"]
    ra, dec = radec(a["v"][r.a.to_numpy(int)]) if len(r) else ([], [])
    r = r.assign(pair=q.pair, ra=ra, dec=dec, px_a=a["px"][r.a.to_numpy(int)], py_a=a["py"][r.a.to_numpy(int)], px_b=b["px"][r.b.to_numpy(int)], py_b=b["py"][r.b.to_numpy(int)],
                 mag_a=a["mag"][r.a.to_numpy(int)], mag_b=b["mag"][r.b.to_numpy(int)])
    return {"shift_limit": limit, "shift_points": int((r.mag < limit).sum()), "shift_reversed": int((out["reversed"].mag < limit).sum()),
            "shift_turned": sum((out[t].mag < limit).sum() for t in TURNS)/len(TURNS)}, r[r.mag < limit].drop(columns=["a", "b"])


def tilt(v, dx, dy):
    """Move directions by small angles in radians, east and north."""
    east = np.stack([-v[:, 1], v[:, 0], np.zeros(len(v))], -1)
    east /= np.linalg.norm(east, axis=1, keepdims=True)
    out = v+dx*east+dy*np.cross(v, east)
    return out/np.linalg.norm(out, axis=1, keepdims=True)


def both(a, b, ka, kb, radius, shift=None):
    va, vb = a["v"][ka], b["v"][kb]
    if shift is not None:
        vb = tilt(vb, *shift)
    i, j = C.mutual(va, vb, chord(radius))
    same = np.abs(a["mag"][ka][i]-b["mag"][kb][j]) < MAG_GAP
    return i[same], j[same]


def on(p, v):
    """Is a direction on the used part of the plate?"""
    ra, dec = radec(v)
    front = (v@p["centre"]) > .3
    out = np.zeros(len(v), bool)
    if front.any():
        x, y = p["wcs"].wcs_world2pix(ra[front], dec[front], 1)
        ny, nx = p["shape"]
        out[front] = (x > D.BORDER) & (x < nx-D.BORDER) & (y > D.BORDER) & (y < ny-D.BORDER)
    return out


def run(q, stars):
    year = float(q.start_ut[:4])+.5
    a, b = plate(q.plate_a, stars, year), plate(q.plate_b, stars, year)
    row = {"pair": q.pair, "kind": q.kind}
    if isinstance(a, str) or isinstance(b, str):
        return row | {"left_out": a if isinstance(a, str) else b}, None, None, None, []
    pixel = max(a["pixel"], b["pixel"])
    ua, ub = unknown(a, pixel), unknown(b, pixel)
    ka, kb = alone(np.flatnonzero(ua), a), alone(np.flatnonzero(ub), b)
    ka, kb = ka[on(b, a["v"][ka])], kb[on(a, b["v"][kb])]
    i, j = both(a, b, ka, kb, R_PAIR*pixel)
    level = []
    for s in OFFSETS:
        p, r = both(a, b, ka, kb, R_PAIR*pixel, np.radians(np.array(s)*pixel/3600))
        level.append((a["mag"][ka][p]+b["mag"][kb][r])/2)
    level = np.concatenate(level)
    limit = next((v for v in LIMITS if (level < v).sum()/len(OFFSETS) <= QUIET), LIMITS[-1])
    mean = (a["mag"][ka][i]+b["mag"][kb][j])/2
    # Losses: known single stars stand in for flashes, found on both plates with like brightness.
    k = on(a, a["known"]) & on(b, a["known"])
    found = []
    for p in (a, b):
        m = np.full(len(a["g"]), np.nan)
        d, n = cKDTree(p["v"]).query(a["known"], distance_upper_bound=chord(R_PAIR*pixel))
        ok = np.isfinite(d)
        m[ok] = p["mag"][n[ok]]
        found.append(m)
    seen = np.abs(found[0]-found[1]) < MAG_GAP
    bins = np.arange(5, 12.6, .5)
    eff = pd.DataFrame({"pair": q.pair, "g": bins[:-1]+.25, "stars": np.histogram(a["g"][k], bins)[0], "both": np.histogram(a["g"][k & seen], bins)[0]})
    rng = np.random.default_rng(1)
    pts = rng.normal(size=(200000, 3))
    pts /= np.linalg.norm(pts, axis=1, keepdims=True)
    radius = np.radians(35)
    pts = pts[(pts@a["centre"]) > np.cos(radius)]
    shared = on(a, pts) & on(b, pts)
    area = shared.sum()/200000*41253
    # Open sky: the share where a flash of this magnitude would beat the known light by EXCESS and is not in a halo.
    spot = pts[shared][:4000]
    if len(spot):
        dark, free = light(spot, a["known"], a["g"], R_KNOWN*pixel), clear(spot, a, pixel) & uncrowded(spot, a, ua) & uncrowded(spot, b, ub)
        eff["open"] = [((dark > g+EXCESS) & free).mean() for g in eff.g]
    else:
        eff["open"] = 0.
    ra, dec = radec(a["v"][ka][i])
    moved_a, moved_b = correction(a, ka[i], ra, dec), correction(b, kb[j], ra, dec)
    hits = pd.DataFrame({"pair": q.pair, "ra": ra, "dec": dec, "east_a": moved_a[:, 0], "north_a": moved_a[:, 1], "east_b": moved_b[:, 0], "north_b": moved_b[:, 1], "mag_a": a["mag"][ka][i], "mag_b": b["mag"][kb][j], "height_a": a["height"][ka][i],
                         "height_b": b["height"][kb][j], "width_a": a["width"][ka][i], "width_b": b["width"][kb][j], "px_a": a["px"][ka][i], "py_a": a["py"][ka][i],
                         "px_b": b["px"][kb][j], "py_b": b["py"][kb][j], "counted": mean < limit})
    row |= {"left_out": "", "area": area, "hours": q.shared_minutes/60, "pixel_a": a["pixel"], "pixel_b": b["pixel"], "scatter_a": a["scatter"],
            "scatter_b": b["scatter"], "spread_a": a["spread"], "spread_b": b["spread"], "spots_a": len(a["mag"]), "spots_b": len(b["mag"]), "limit": limit, "single_a": int((a["mag"][ka] < limit).sum()),
            "single_b": int((b["mag"][kb] < limit).sum()), "points": int((mean < limit).sum()), "chance": (level < limit).sum()/len(OFFSETS)}
    more, moved = shifted(q, a, b, ka, kb, i, j, pixel)
    plates = []
    for name, night, p, u in ((q.plate_a, q.night, a, ua), (q.plate_b, getattr(q, "night_b", q.night), b, ub)):
        s = u & (p["mag"] < DEEP)
        plates.append((name, night, p["pixel"], p["v"][s].astype("f4"), p["wcs"].to_header(relax=True).tostring(), p["shape"], p["centre"]))
    return row | more, hits, eff, moved, plates


STARS = None


def work(q):
    return run(q, STARS)


if __name__ == "__main__":
    name = sys.argv[1]
    check_lock(name)
    STARS = Stars()
    pairs = [Row(**t) for t in pd.read_csv(listed(name)).to_dict("records")]
    with get_context("fork").Pool(8) as pool:
        done = pool.map(work, pairs, chunksize=2)
    out = HERE/"results"
    out.mkdir(exist_ok=True)
    pd.DataFrame([d[0] for d in done]).round(3).to_csv(out/f"{name}-pairs.csv", index=False, lineterminator="\n")
    for k, kind in ((1, "points"), (2, "efficiency"), (3, "shifted")):
        t = [d[k] for d in done if d[k] is not None and len(d[k])]
        if t:
            pd.concat(t).round(4).to_csv(out/f"{name}-{kind}.csv", index=False, lineterminator="\n")
    with open(HERE/"data"/f"{name}-spots.pickle", "wb") as f:
        pickle.dump({p[0]: p[1:] for d in done for p in d[4]}, f)
    t = pd.DataFrame([d[0] for d in done])
    print("left out:", t.left_out[t.left_out != ""].value_counts().to_dict())
    g = t[t.left_out == ""]
    print("pairs", len(g), "coverage %.0f" % (g.area*g.hours).sum(), "points", int(g.points.sum()), "by chance %.2f" % g.chance.sum())
    if "shift_points" in g:
        s = g[g.shift_points.notna()]
        print("two places:", len(s), "pairs, coverage %.0f" % (s.area*s.hours).sum(), "shifted points", int(s.shift_points.sum()), "with the shift reversed", int(s.shift_reversed.sum()))
