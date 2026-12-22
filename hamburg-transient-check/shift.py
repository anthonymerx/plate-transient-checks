"""Test one common shift between transients and bright stars. See PROTOCOL.md."""
import csv
import io
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TRANSIENTS = {  # plate: epoch, [(RA, Dec, V)] from Table 3 of arXiv 2606.08319v4
    "63054": (1951.17, [("02 28 28.3", "+57 07 55", 7.1), ("02 19 00.5", "+57 31 53", 7.9), ("02 16 49.5", "+57 06 38", 9.1)]),
    "63501": (1953.30, [("13 14 07.1", "+18 08 31", 10.2), ("13 14 08.8", "+18 08 07", 10.4), ("13 14 08.0", "+18 07 47", 10.5)]),
}
TOL, REACH, LEAST = 5., 1.5*3600, 10.


def degrees(ra, dec):
    h, m, s = map(float, ra.split())
    d, dm, ds = map(float, dec[1:].split())
    return 15*(h+m/60+s/3600), (1 if dec[0] == "+" else -1)*(d+dm/60+ds/3600)


def download(query, cut):
    """Plain VizieR query, trying the mirrors in turn."""
    text = urllib.parse.urlencode(query)+"&"+cut.replace("=<", "=%3C")
    for host in ("vizier.cfa.harvard.edu", "vizier.cds.unistra.fr", "vizier.nao.ac.jp", "vizier.iucaa.in"):
        try:
            data = urllib.request.urlopen(f"https://{host}/viz-bin/asu-tsv?{text}", timeout=90).read().decode()
            if "#INFO" in data or "RAmdeg" in data or "RA_ICRS" in data:
                return data
        except OSError as error:
            print(host, error, file=sys.stderr)
    raise SystemExit("No VizieR mirror answered")


def stars(plate):
    path = HERE/f"stars_{plate}.csv"
    if not path.exists():
        ra, dec = np.mean([degrees(a, d) for a, d, _ in TRANSIENTS[plate][1]], 0)
        rows = []
        for cat, cols, cut, epoch in (("I/355/gaiadr3", "RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag", "Gmag=<12", 2016.0),
                                      ("I/259/tyc2", "RAmdeg,DEmdeg,pmRA,pmDE,VTmag", "VTmag=<9", 2000.0)):
            text = download({"-source": cat, "-c": f"{ra:.5f} {dec:+.5f}", "-c.rd": 3, "-out": cols, "-out.max": 200000}, cut)
            for line in text.splitlines():
                v = line.split("\t")
                try:
                    v = [float(z) if z.strip() else 0. for z in v]
                except ValueError:
                    continue
                if len(v) == 5 and (v[0] or v[1]):
                    rows.append([cat, epoch, *v])
        with path.open("w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([["catalogue", "epoch", "ra", "dec", "pmra", "pmdec", "mag"], *rows])
    with path.open() as f:
        t = [[float(z) for z in r[1:]] for r in list(csv.reader(f))[1:]]
    return np.array(t)


def tangent(ra, dec, ra0, dec0):
    """Gnomonic projection in arcseconds."""
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(dec0)*np.sin(dec)+np.cos(dec0)*np.cos(dec)*np.cos(ra-ra0)
    x = np.cos(dec)*np.sin(ra-ra0)/c
    y = (np.cos(dec0)*np.sin(dec)-np.sin(dec0)*np.cos(dec)*np.cos(ra-ra0))/c
    return np.stack([x, y], -1)*206264.806


def setup(plate):
    year, items = TRANSIENTS[plate]
    pos = np.array([degrees(a, d) for a, d, _ in items])
    ra0, dec0 = pos.mean(0)
    s = stars(plate)
    dt = year-s[:, 0]
    dec = s[:, 2]+s[:, 4]*dt/3.6e6
    ra = s[:, 1]+s[:, 3]*dt/3.6e6/np.cos(np.radians(dec))
    return tangent(*pos.T, ra0, dec0), np.array([m for *_, m in items]), tangent(ra, dec, ra0, dec0), s[:, 5]


def matches(t, tm, xy, mag, tree):
    first = np.flatnonzero((np.hypot(*(xy-t[0]).T) < REACH) & (mag < tm[0]+.5))
    out = []
    shifts = xy[first]-t[0]
    keep = np.hypot(*shifts.T) > LEAST
    first, shifts = first[keep], shifts[keep]
    near = [tree.query_ball_point(t[k]+shifts, TOL) for k in (1, 2)]
    for i, d, p, q in zip(first, shifts, *near):
        for j in p:
            for k in q:
                diff = tm-mag[[i, j, k]]
                if (diff > -.5).all() and np.ptp(diff) < 1:
                    out.append((d, [i, j, k], diff))
    return out


def main():
    from scipy.spatial import cKDTree
    for plate in TRANSIENTS:
        t, tm, xy, mag = setup(plate)
        tree = cKDTree(xy)
        found = matches(t, tm, xy, mag, tree)
        rng = np.random.default_rng(19510304)
        hits = 0
        for _ in range(10000):
            moved = t.copy()
            r, a = rng.uniform(120, 1200, 2), rng.uniform(0, 2*np.pi, 2)
            moved[1:] += np.stack([r*np.cos(a), r*np.sin(a)], 1)
            hits += bool(matches(moved, tm, xy, mag, tree))
        print(plate, len(mag), "stars. Shifts matching all three:", len(found), "| random trials with a match:", hits, "of 10000")
        for d, ids, diff in found:
            print("   shift east, north (arcsec)", np.round(d, 1), "star magnitudes", np.round(mag[ids], 2), "difference", np.round(diff, 2),
                  "misses", [round(float(np.hypot(*(xy[s]-t[k]-d))), 1) for k, s in enumerate(ids)])
        # Is any transient simply at the place of a catalogue star?
        for k in range(3):
            dist, j = tree.query(t[k])
            print("   nearest star to transient", k+1, round(float(dist), 1), "arcsec, mag", round(float(mag[j]), 2), "given as", tm[k])


if __name__ == "__main__":
    main()
