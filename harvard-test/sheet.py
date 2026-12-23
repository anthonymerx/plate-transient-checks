"""Show and measure the cutouts: north up, 6 arcminutes wide, magnitudes from the known stars in each cutout.

python sheet.py tuning FIRST LAST OUTPUT.png     needs matplotlib
"""
import sys

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage

import match as M
from fetch import HERE, check_lock

SIZE, STEP = 360., 2.       # arcseconds


def view(path, ra, dec, size=SIZE, step=STEP):
    """The cutout on a grid of the sky centred on the point, north up and east left. Bright is positive."""
    with fits.open(path) as f:
        h = next(x for x in f if x.data is not None)
        d, w = h.data.astype("f4"), WCS(h.header)
    n = int(size/step/2)
    x, y = np.meshgrid(np.arange(n, -n-1, -1)*step, np.arange(-n, n+1)*step)
    r, q = M.untangent(np.column_stack([x.ravel(), y.ravel()]), ra, dec)
    px, py = w.all_world2pix(r, q, 0)
    out = ndimage.map_coordinates(d, [py, px], order=1, cval=np.nan).reshape(x.shape)
    return out


def measure(path, ra, dec, stars, year):
    """Magnitude and offset in arcseconds of the brightest spot within 30 arcseconds, and the faintest known star that is plainly seen."""
    big = view(path, ra, dec, 570., 2.)
    if np.isfinite(big).mean() < .5:
        return np.nan, np.nan, np.nan
    d = np.where(np.isfinite(big), big, np.nanmedian(big))
    d = ndimage.gaussian_filter(d-ndimage.median_filter(d, 41), 1.5)
    noise = 1.4826*np.median(np.abs(d-np.median(d)))
    flux = ndimage.uniform_filter(d, 9)
    n = d.shape[0]//2
    sra, sdec, g = stars.around(M.unit(ra, dec), .09, year)
    xy = M.C.tangent(sra, sdec, ra, dec)/2.
    ok = (np.abs(xy) < n-6).all(1) & (np.hypot(*xy.T) > 20)
    ix, iy = np.round(n-xy[ok, 0]).astype(int), np.round(n+xy[ok, 1]).astype(int)
    f, m = np.array([flux[max(b-3, 0):b+4, max(a-3, 0):a+4].max() for a, b in zip(ix, iy)]), g[ok]
    seen = f > 5*noise/3
    if seen.sum() < 4:
        return np.nan, np.nan, np.nan
    fit = np.polyfit(np.log10(f[seen]), m[seen], 1)
    yy, xx = np.mgrid[:d.shape[0], :d.shape[1]]
    near = np.where(np.hypot(xx-n, yy-n) < 15, flux, -np.inf)
    k = np.unravel_index(np.argmax(near), near.shape)
    if near[k] < 5*noise/3:
        return np.nan, np.nan, float(np.quantile(m[seen], .9))
    return float(np.polyval(fit, np.log10(near[k]))), float(2*np.hypot(k[1]-n, k[0]-n)), float(np.quantile(m[seen], .9))


def spots(path, ra, dec, size=570.):
    """All star-like spots of a cutout: strength over noise, and place east and north of the point in arcseconds by Harvard's own position."""
    d = view(path, ra, dec, size, 2.)
    if np.isfinite(d).mean() < .4:
        return np.zeros((0, 3))
    gone = ~np.isfinite(d)
    d = np.where(gone, np.nanmedian(d), d)
    small = ndimage.median_filter(d[::4, ::4], 17)
    d = d-np.kron(small, np.ones((4, 4)))[:d.shape[0], :d.shape[1]]
    d[ndimage.binary_dilation(gone, iterations=6)] = 0
    n = d.shape[0]//2
    out = []
    for sigma in (2, 4, 7):
        f = ndimage.gaussian_filter(d, sigma)-ndimage.gaussian_filter(d, 2.5*sigma)
        noise = max(1.4826*np.median(np.abs(f-np.median(f))), 1e-6)
        y, x = np.nonzero((f == ndimage.maximum_filter(f, 7)) & (f > 4*noise))
        out.append(np.column_stack([f[y, x]/noise, -2.*(x-n), 2.*(y-n)]))
    out = np.concatenate(out)
    return out[np.argsort(-out[:, 0])]


def offset(s, xy, reach=100., width=7.):
    """Shift that brings the most spots onto known stars, and how many stars it explains. Harvard's positions are off by up to an arcminute."""
    s = s[s[:, 0] >= 6][:80]
    if not len(s) or not len(xy):
        return np.zeros(2), 0
    gap = (xy[None]-s[:, None, 1:]).reshape(-1, 2)
    star = np.tile(np.arange(len(xy)), len(s))
    ok = np.hypot(*gap.T) < reach
    gap, star = gap[ok], star[ok]
    if not len(gap):
        return np.zeros(2), 0
    near = M.cKDTree(gap).query_ball_point(gap, width)
    votes = np.array([len(set(star[n])) for n in near])
    k = np.argmax(votes-np.hypot(*gap.T)/40)        # small shifts are far more common than large ones
    return np.median(gap[near[k]], axis=0), int(votes[k])


SEEN, SAME, STARS = 8., 12., 3      # strength of a spot that is there, how far apart in arcseconds it may lie on two plates, stars needed to place a cutout


def judge(g, point, pixel, stars, year):
    """Verdict on one place from its cutouts: 'not on both', 'there on other nights', 'cannot tell' or 'flash'.

    The two plates of the night are placed by the fit of the small scans and then by the stars in the cutout, the others by the stars alone.
    """
    ra, dec = g.ra.iloc[0], g.dec.iloc[0]
    sra, sdec, mag = stars.around(M.unit(ra, dec), .1, year)
    xy = M.C.tangent(sra, sdec, ra, dec)
    xy = xy[(mag < 14.8) & (np.abs(xy) < 285).all(1)]
    same = max(SAME, .3*pixel)
    found = {}
    for r in g[g.role != "other"].itertuples():
        s = spots(HERE/"data"/"cutouts"/r.file, ra, dec)
        first = np.array([point["east_"+r.role], point["north_"+r.role]])
        s[:, 1:] += first
        shift, n = offset(s, xy, reach=.5*pixel)
        if n < STARS:
            shift = np.zeros(2)
        s[:, 1:] += shift
        found[r.file] = (r.role, n, first+shift, s)
    a, b = (next((f for f in found.values() if f[0] == k), None) for k in "ab")
    if a is None or b is None:
        return "cannot tell", found
    # Plates of other nights are laid over the stars and over what the two plates show around the point.
    around = np.concatenate([xy]+[f[3][f[3][:, 0] >= 10, 1:] for f in (a, b)])
    around = around[np.hypot(*around.T) > max(.7*pixel, 20)]
    single = np.array([i for i in range(len(around)) if not (np.hypot(*(around[:i]-around[i]).T) < 10).any()], int)
    for r in g[g.role == "other"].itertuples():
        s = spots(HERE/"data"/"cutouts"/r.file, ra, dec)
        shift, n = offset(s, around[single])
        s[:, 1:] += shift
        found[r.file] = ("other", n, shift, s)
    near = [s[(np.hypot(s[:, 1], s[:, 2]) < max(.7*pixel, 20)) & (s[:, 0] >= SEEN)] for s in (a[3], b[3])]
    match = [(min(p[0], q[0]), (p[1]+q[1])/2, (p[2]+q[2])/2) for p in near[0] for q in near[1] if np.hypot(p[1]-q[1], p[2]-q[2]) <= same]
    if not match:
        return "not on both", found
    strength, east, north = max(match)
    # A plate that cannot be laid over the others may show that something is there, but not that nothing is.
    every = [f for f in found.values() if f[0] == "other"]
    other = [f for f in every if f[1] >= 2 or (f[1] and len(single) == 1)]
    for _, _, _, s in every:
        if (np.hypot(s[:, 1]-east, s[:, 2]-north)[s[:, 0] >= min(SEEN, strength/3)] <= 1.5*same).any():
            return "there on other nights", found
    return ("flash" if len(other) >= 2 else "cannot tell"), found


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    name, first, last, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    check_lock(name)
    t = pd.read_csv(HERE/"results"/f"{name}-cutouts.csv")
    stars = M.Stars()
    groups = list(t.groupby(["pair", "ra", "dec"], sort=False))[first:last]
    fig, ax = plt.subplots(len(groups), 5, figsize=(12.5, 2.6*len(groups)), squeeze=False)
    for row, ((pair, ra, dec), g) in zip(ax, groups):
        for a in row:
            a.axis("off")
        n = np.array(stars.tree.query_ball_point(M.unit(ra, dec), M.chord(60)), int)
        text = []
        for a, r in zip(row, g.itertuples()):
            path = HERE/"data"/"cutouts"/r.file
            d = view(path, ra, dec)
            mag, off, deep = measure(path, ra, dec, stars, float(str(r.night)[:4]))
            a.imshow(d, cmap="gray_r", origin="lower", vmin=np.nanpercentile(d, 10), vmax=np.nanpercentile(d, 99.7))
            a.add_patch(plt.Circle((d.shape[1]/2, d.shape[0]/2), 15, fill=False, color="r", lw=.6))
            a.set_title(f"{r.plate} {r.night} m {mag:.1f} {off:.0f}\"", fontsize=7)
            text.append(f"{r.plate} {mag:.1f} at {off:.0f}\"")
        print(f"{pair} {ra:.3f} {dec:+.3f} known within 60\": {np.sort(stars.g[n])[:4].round(1).tolist()} |", "; ".join(text), flush=True)
    plt.tight_layout()
    plt.savefig(out, dpi=80)
