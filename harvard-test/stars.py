"""All stars to magnitude 16 from ATLAS-REFCAT2 (Tonry et al. 2018), with places and motions from Gaia. fetch_stars.sh gets the file.

python stars.py       reads data/refcat/refcat2-00-16.tbz and writes data/stars-place.npy, stars-motion.npy (mas a year) and stars-blue.npy
"""
import gzip
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"data"/"refcat"/"refcat2-00-16.tbz"
USE = [0, 1, 4, 6, 8, 21]       # ra, dec (1e-8 deg), motions (0.01 mas a year), Gaia G and g (0.001 mag)
FAINT = 15.


def yale():
    """The Yale Bright Star Catalogue."""
    path = HERE/"data"/"refcat"/"bsc5.dat.gz"
    if not path.exists():
        request = urllib.request.Request("http://tdc-www.harvard.edu/catalogs/bsc5.dat.gz", headers={"User-Agent": "plate-records"})
        with urllib.request.urlopen(request, timeout=100) as r:
            path.write_bytes(r.read())
    rows = []
    for t in gzip.decompress(path.read_bytes()).decode("latin-1").splitlines():
        if not t[75:90].strip() or not t[102:107].strip():
            continue        # novae and clusters of the old list have no place
        ra = 15*(int(t[75:77])+int(t[77:79])/60+float(t[79:83])/3600)
        dec = (int(t[84:86])+int(t[86:88])/60+int(t[88:90])/3600)*(-1 if t[83] == "-" else 1)
        color = float(t[109:114]) if t[109:114].strip() else 0.
        motion = [1000*float(t[p:p+6]) if t[p:p+6].strip() else 0. for p in (148, 154)]
        rows.append([ra, dec, *motion, float(t[102:107])+.6*color])      # g lies between V and B
    assert len(rows) > 9000
    return np.array(rows)


def tycho():
    """Tycho-2 (Hog et al. 2000) from HEASARC, moved to 2016 like the rest."""
    path = HERE/"data"/"tycho2.tdat.gz"
    if not path.exists():
        request = urllib.request.Request("https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/heasarc_tycho2.tdat.gz", headers={"User-Agent": "plate-records"})
        with urllib.request.urlopen(request, timeout=600) as r:
            path.write_bytes(r.read())
    with gzip.open(path, "rt", encoding="latin-1") as f:
        for line in f:
            if line.startswith("<DATA>"):
                break
        t = pd.read_csv(f, sep="|", header=None, usecols=[4, 5, 17, 19, 25, 26], comment="<")
    move = t[[4, 5]].fillna(0).to_numpy(float)
    b, v = t[17].to_numpy(float), t[19].to_numpy(float)
    ra, dec = t[25].to_numpy(float), t[26].to_numpy(float)
    dec2 = dec+16*move[:, 1]/3.6e6
    ra2 = ra+16*move[:, 0]/3.6e6/np.cos(np.radians(dec))
    return np.column_stack([ra2 % 360, dec2, move, np.where(np.isnan(b), v, np.where(np.isnan(v), b, (b+v)/2))])


def added(a, h, name, gap):
    """Stars of a second catalogue that have no star within 20 arcseconds at most this much fainter in the first."""
    def unit(t):
        r, d = np.radians(t[:, 0]), np.radians(t[:, 1])
        return np.stack([np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)], -1)
    h = h[np.isfinite(h).all(1)]
    b = a[a[:, 4] < h[:, 4].max()+gap]
    near = cKDTree(unit(b)).query_ball_point(unit(h), np.radians(20/3600))
    best = np.array([b[n, 4].min() if n else 99. for n in near])
    out = h[best > h[:, 4]+gap]
    print(name, len(h), "stars,", len(out), "of them added, brightest", np.sort(out[:, 4])[:5].round(1))
    return np.concatenate([a, out])


def main():
    parts, n, stars = [], 0, 0
    with tarfile.open(SOURCE, "r|bz2") as tar:
        for member in tar:
            if not member.isfile() or not member.name.endswith(".rc2"):
                continue
            a = pd.read_csv(tar.extractfile(member), header=None, usecols=USE, dtype="int64").to_numpy("int64")
            g = np.where((a[:, 5] > 0) & (a[:, 5] < 25000), a[:, 5], np.where(a[:, 4] > 0, a[:, 4], 99000))/1000
            parts.append(np.column_stack([a[:, :2]*1e-8, a[:, 2:4]*.01, g])[g < FAINT])
            n += 1
            stars += len(a)
            if n % 10000 == 0:
                print(n, "files", stars, "stars", flush=True)
    a = np.concatenate(parts)
    a = added(a, yale(), "Yale", 1.5)
    a = added(a, tycho(), "Tycho-2", 1.)
    np.save(HERE/"data"/"stars-place.npy", a[:, :2])
    np.save(HERE/"data"/"stars-motion.npy", a[:, 2:4].astype("f4"))
    np.save(HERE/"data"/"stars-blue.npy", a[:, 4].astype("f4"))
    print(n, "files", stars, "stars,", len(a), "kept, magnitudes", np.quantile(a[:, 4], [0, .01, .5]).round(1))


if __name__ == "__main__":
    main()
