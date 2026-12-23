"""Find spots on a small scan and place them on the sky. A pixel is 0.176 mm on the plate."""
import base64
import gzip
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE.parent/"two-lens-test"))     # after this folder: both have a vet.py
import coincide as C        # noqa: E402

from fetch import paths      # noqa: E402

SIGMA = 5.          # a spot must stand out this much from the noise around it
BORDER = 25         # pixels at the edge of the scan that are not used
CLOCK = .01         # days, plates with a less certain time are not used


def record(plate):
    return json.loads(paths(plate)[1].read_text())


def clock_ok(plate):
    """One exposure in the log, and its time known to better than a quarter of an hour."""
    a = record(plate)["astrometry"]
    if not a or not a["b01HeaderGz"]:
        return False
    e = [x for x in a["exposures"] if x]
    return len(e) == 1 and e[0]["dateAccDays"] is not None and e[0]["dateAccDays"] <= CLOCK


def sky(plate):
    """Harvard's own plate solution for the small scan, or None when the plate has none or several."""
    h = fits.Header.fromstring(gzip.decompress(base64.b64decode(record(plate)["astrometry"]["b01HeaderGz"])), sep="\n")
    if "CTYPE1A" in h:
        return None
    w = fits.Header()
    w["CTYPE1"], w["CTYPE2"], w["CUNIT1"], w["CUNIT2"], w["RADESYS"] = "RA---TPV", "DEC--TPV", "deg", "deg", "ICRS"
    for k in ("CRVAL1", "CRVAL2"):
        w[k] = h[k]
    # Scans are not whole multiples of 16 pixels. The small scan was made before Harvard turned the scan, and the rest was cut off
    # at its end. Measured on 191 practice plates: no shift at 0 degrees, the rest in x and y at 180, in y at 270. 90 follows by symmetry.
    m = record(plate)["mosaic"]
    high, wide = m["b01Height"] % 16, m["b01Width"] % 16
    cut = {180: (wide, high), 270: (0, high), 90: (wide, 0)}.get(m["legacyRotation"] or 0, (0, 0))
    for k, c in zip(("CRPIX1", "CRPIX2"), cut):
        w[k] = (h[k]-c-.5)/16+.5
    for k in ("CD1_1", "CD1_2", "CD2_1", "CD2_2"):
        w[k] = h[k]*16
    for k in h:
        if k.startswith(("PV1_", "PV2_")):
            w[k] = h[k]
    return WCS(w)


def turn(plate):
    """Quarter turns that bring the scan to the orientation of its plate solution."""
    return {90: -1, 180: 2, -180: 2, -90: 1}.get(record(plate)["astrometry"]["rotationDelta"] or 0, 0)


def image(plate):
    with fits.open(paths(plate)[0]) as f:
        d = f[1].data.astype("f4")
    return np.rot90(d, k=turn(plate))


def spots(d):
    """Position (FITS pixels), height over noise, flux and compactness (1 for a point on an even background) of local maxima."""
    small = d[::2, ::2]
    level = np.kron(ndimage.median_filter(small, size=15), np.ones((2, 2)))[:d.shape[0], :d.shape[1]]
    level = np.pad(level, [(0, d.shape[0]-level.shape[0]), (0, d.shape[1]-level.shape[1])], mode="edge")
    e = d-level
    n = 40
    noise = np.zeros([s//n+1 for s in d.shape], "f4")
    for i in range(noise.shape[0]):
        for j in range(noise.shape[1]):
            b = e[i*n:(i+1)*n, j*n:(j+1)*n]
            noise[i, j] = 1.4826*np.median(np.abs(b-np.median(b))) if b.size else 0
    noise = ndimage.median_filter(noise, 3)
    noise = np.maximum(np.kron(noise, np.ones((n, n)))[:d.shape[0], :d.shape[1]], 5)
    top = (e == ndimage.maximum_filter(e, 3)) & (e > SIGMA*noise)
    top[:BORDER] = top[-BORDER:] = top[:, :BORDER] = top[:, -BORDER:] = False
    y, x = np.nonzero(top)
    g = np.arange(-2, 3)
    box = np.maximum(e[y[:, None, None]+g[None, :, None], x[:, None, None]+g[None, None, :]], 0)
    near = box[:, 1:4, 1:4]
    w = near.sum((1, 2))
    cx = x+(near.sum(1)*g[1:4]).sum(1)/w
    cy = y+(near.sum(2)*g[1:4]).sum(1)/w
    # Flux of the inner 3 x 3 pixels over the ring around them, so that bumps in the glow of a bright star count for little.
    v, u = (q.ravel() for q in np.mgrid[-4:5, -4:5])
    ring = (np.hypot(u, v) > 2.9) & (np.hypot(u, v) < 4.3)
    around = np.median(e[y[:, None]+v[ring], x[:, None]+u[ring]], 1)
    core = e[y[:, None, None]+g[None, 1:4, None], x[:, None, None]+g[None, None, 1:4]].sum((1, 2))-9*around
    return np.column_stack([cx+1, cy+1, e[y, x]/noise[y, x], np.maximum(core, 1), core/np.maximum(w, 1)])
