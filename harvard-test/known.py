"""Places of galaxies, nebulae and clusters (NGC, IC) and of variable stars (GCVS)."""
import re
import urllib.request
from functools import cache

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from fetch import HERE

NGC = "https://raw.githubusercontent.com/mattiaverga/OpenNGC/master/database_files/NGC.csv"
GCVS = "http://www.sai.msu.su/gcvs/gcvs/gcvs5/gcvs5.txt"


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)], -1)


def chord(arcsec):
    return 2*np.sin(np.radians(arcsec/3600)/2)


def get(url, path):
    if not path.exists():
        with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "plate-records"}), timeout=300) as r:
            path.write_bytes(r.read())
    return path


@cache
def nebulae():
    """Places, radii in arcseconds and names of NGC and IC objects that a small camera could show."""
    t = pd.read_csv(get(NGC, HERE/"data"/"NGC.csv"), sep=";", low_memory=False)
    t = t[t.RA.notna() & t.Dec.notna() & ~t.Type.isin(["*", "**", "*Ass", "NonEx", "Dup", "Other"])]
    h = t.RA.str.split(":", expand=True).astype(float)
    d = t.Dec.str.replace("-", "", regex=False).str.replace("+", "", regex=False).str.split(":", expand=True).astype(float)
    ra = 15*(h[0]+h[1]/60+h[2]/3600)
    dec = (d[0]+d[1]/60+d[2]/3600)*np.where(t.Dec.str.startswith("-"), -1, 1)
    blue = t["B-Mag"].fillna(t["V-Mag"]+.7)
    keep = ~(blue > 14.5)
    return unit(ra[keep], dec[keep]), (t.MajAx.fillna(1)*30)[keep].to_numpy(), t.Name[keep].to_numpy(), blue[keep].to_numpy()


@cache
def variables():
    """Places, brightest and faintest magnitude, period and names of the General Catalogue of Variable Stars, from www.sai.msu.su/gcvs/gcvs/gcvs5/gcvs5.txt."""
    rows = []
    for line in get(GCVS, HERE/"data"/"gcvs5.txt").read_text(encoding="koi8-r").splitlines():
        c = line.split("|")
        t = c[2].strip() if len(c) > 10 else ""
        top = re.search(r"\d+\.?\d*", c[4]) if t else None
        if len(t) < 16 or top is None:
            continue
        s = -1 if "-" in t else 1
        r, d = re.split(r"[+-]", t.rstrip(": "), maxsplit=1)
        low = re.search(r"\(?\s*(\d+\.?\d*)\s*(\))?", c[5])
        rows.append([15*(int(r[:2])+int(r[2:4])/60+float(r[4:])/3600), s*(int(d[:2])+int(d[2:4])/60+float(d[4:].strip(": ") or 0)/3600),
                     float(top[0]), float(low[1]) if low else np.nan, " ".join(c[1].replace("*", " ").split())+f" ({c[3].strip()}, {top[0]} to {c[5].strip(' <')})"])
    t = pd.DataFrame(rows, columns=["ra", "dec", "top", "low", "name"])
    return unit(t.ra, t.dec), t.top.to_numpy(), t.name.to_numpy()


def nebula(v, pixel):
    """Name of an object whose disc, widened by 1.6 pixels, holds the direction, or ""."""
    place, radius, names, blue = nebulae()
    n = np.array(trees()[0].query_ball_point(v, chord(7200)), int)
    if not len(n):
        return ""
    d = np.degrees(np.linalg.norm(place[n]-v, axis=1))*3600
    n, d = n[d < radius[n]+1.6*pixel], d[d < radius[n]+1.6*pixel]
    return f"{names[n[np.argmin(d)]]} B {blue[n[np.argmin(d)]]:.1f}" if len(n) else ""


def variable(v, mag, pixel):
    """Name of a variable star at the place that can be this bright, or ""."""
    place, top, names = variables()
    s = [x for x in trees()[1].query_ball_point(v, chord(max(.7*pixel, 20))) if top[x] < mag+1.5]
    if not s:
        return ""
    d = np.linalg.norm(place[s]-v, axis=1)
    return names[s[np.argmin(d)]]+', %.0f"' % (np.degrees(d.min())*3600)


@cache
def trees():
    return cKDTree(nebulae()[0]), cKDTree(variables()[0])
