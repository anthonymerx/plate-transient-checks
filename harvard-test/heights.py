"""Flashes seen from two places at once. A light at a finite distance is shifted against the stars along a line that the clock fixes.

The same search with the line of shifts turned on the sky cannot find anything real. Reversed, by 180 degrees, it counts chance.
Turned by other angles it sets the limit in brightness, so that the count that is compared is not the one that was used to choose.
"""
from functools import cache

import erfa
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from fetch import HERE

SITES = {"Cambridge": (42.3808, -71.1283, .024), "Oak Ridge": (42.5053, -71.5583, .183), "Bloemfontein": (-29.0383, 26.4042, 1.387)}      # degrees east, km
NEAREST = 5000.     # km, nearer lights would need a strip many degrees long
R_PAIR, MAG_GAP = 1.4, 2.        # as in match.py
MOMENTS = 7         # times tried between the start and the end of the shared exposure


@cache
def years():
    t = pd.read_csv(HERE/"data"/"sites.csv").dropna(subset=["site"])
    return t.groupby(["camera", "year"]).site.agg(lambda s: "/".join(sorted(set(s)))).to_dict()


@cache
def plates():
    path = HERE/"plate-sites.csv"
    return pd.read_csv(path, keep_default_na=False).set_index("plate").site.to_dict() if path.exists() else {}


def site(plate, start_ut):
    """Where a plate was taken."""
    return plates().get(plate) or by_year(plate, start_ut)


def by_year(plate, start_ut):
    """Where the camera of a plate stood that year, from sites.csv. A name with a slash means that it moved, "" that nothing is known."""
    camera, year = plate.rstrip("0123456789"), int(start_ut[:4])
    known = years()
    return next((known[camera, y] for d in range(4) for y in (year-d, year+d) if (camera, y) in known), "")


def place(site, mjd):
    """Position in km from Earth's center, on J2000 axes."""
    lat, lon, up = SITES[site]
    f = 1/298.257
    p = np.radians(lat)
    n = 6378.137/np.sqrt(1-f*(2-f)*np.sin(p)**2)
    turn = np.radians((280.46061837+360.98564736629*(mjd-51544.5)+lon) % 360)
    r = np.array([(n+up)*np.cos(p)*np.cos(turn), (n+up)*np.cos(p)*np.sin(turn), (n*(1-f)**2+up)*np.sin(p)])
    return erfa.pmat76(2400000.5, mjd).T@r


def seen_from(v, here, there, distance):
    """Direction from there of a light seen from here in direction v at a distance in km."""
    w = np.atleast_2d(v)*distance+(here-there)
    return w/np.linalg.norm(w, axis=1, keepdims=True)


def turned(h, axis, degrees):
    """A vector turned around the line of sight."""
    t = np.radians(degrees)
    return h*np.cos(t)+np.cross(axis, h)*np.sin(t)+axis*(axis@h)*(1-np.cos(t))


def search(a, b, ka, kb, site_a, site_b, start, minutes, pixel, turn=0):
    """Pairs of spots that one light at NEAREST or farther could have made: index in ka, index in kb, distance in km (inf for no shift).

    With turn, the line of shifts is turned by so many degrees on the sky. Then nothing real can match.
    """
    if not len(ka) or not len(kb):
        return []
    tree = cKDTree(b["v"][kb])
    base = [turned(place(site_a, t)-place(site_b, t), a["centre"], turn) for t in start+np.linspace(0, minutes/1440, MOMENTS)]
    length = np.linalg.norm(base[0])
    shifts = np.arange(0, length/NEAREST, .7*np.radians(pixel/3600))
    best = {}
    for d in shifts:
        for h in base if d else base[:1]:
            u = a["v"][ka]+d*h/length
            u = u/np.linalg.norm(u, axis=1, keepdims=True)
            for i, near in enumerate(tree.query_ball_point(u, 2*np.sin(np.radians(R_PAIR*pixel/3600)/2))):
                for j in near:
                    if abs(a["mag"][ka[i]]-b["mag"][kb[j]]) < MAG_GAP:
                        off = float(np.linalg.norm(u[i]-b["v"][kb[j]]))
                        if (i, j) not in best or off < best[i, j][0]:
                            best[i, j] = (off, length/d if d else np.inf)
    return [(i, j, far) for (i, j), (off, far) in best.items()]
