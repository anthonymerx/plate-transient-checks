"""What is at a place on small scans of other nights? A star the catalogues lack is there again, a flash is not."""
import pickle

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

import match as M
from fetch import HERE

APART = 2           # days between nights


class Nights:
    def __init__(self, name):
        with open(HERE/"data"/f"{name}-spots.pickle", "rb") as f:
            self.plates = pickle.load(f)
        self.names = list(self.plates)
        self.day = np.array([pd.Timestamp(self.plates[p][0]).toordinal() for p in self.names])
        self.centre = np.array([self.plates[p][5] for p in self.names])
        self.pixel = np.array([self.plates[p][1] for p in self.names])
        self.wcs, self.tree = {}, {}

    def at(self, v, *nights):
        """Nights other than this one with a plate that covers the place, and those with an unexplained spot there."""
        away = np.all([np.abs(self.day-pd.Timestamp(n).toordinal()) >= APART for n in nights], axis=0)
        near = np.flatnonzero((self.centre@v > .8) & away)
        covered, seen = set(), set()
        for k in near:
            p = self.names[k]
            _, pixel, spots, header, shape, centre = self.plates[p]
            if p not in self.wcs:
                self.wcs[p] = WCS(fits.Header.fromstring(header))
                self.tree[p] = M.cKDTree(spots) if len(spots) else None
            if M.on({"wcs": self.wcs[p], "shape": shape, "centre": centre}, v[None])[0]:
                covered.add(self.day[k])
                if self.tree[p] is not None and self.tree[p].query(v)[0] < M.chord(M.R_PAIR*pixel):
                    seen.add(self.day[k])
        return len(covered), len(seen)

    def knocked(self, v, mag, plate, stars, year):
        """Share of stars like a bright neighbour of the point that have an unexplained spot displaced like it: high after a knock on the mount."""
        _, pixel, spots, _, _, _ = self.plates[plate]
        if len(spots) < 5:
            return 0.
        ra0, dec0 = M.radec(v)
        ra, dec, g = stars.around(v, 5., year)
        xy = M.C.tangent(ra, dec, ra0, dec0)/pixel
        here = M.C.tangent(*M.radec(spots.astype(float)), ra0, dec0)/pixel
        tree = M.cKDTree(np.where(np.isfinite(here), here, 1e9))
        share = 0.
        for k in np.flatnonzero((np.hypot(*xy.T) < 12) & (g < mag-1)):
            like = np.flatnonzero((np.abs(g-g[k]) < .7) & (np.hypot(*(xy-xy[k]).T) > 12))[:60]
            if len(like) >= 5:
                share = max(share, float((tree.query(xy[like]-xy[k])[0] < 1.2).mean()))
        return share
