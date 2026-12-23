"""What is known at the place of each point? NGC and IC objects, variable stars, then asteroids and planets at that minute.

python vet.py tuning | test
"""
import json
import re
import sys
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd
from astropy.coordinates import get_body
from astropy.time import Time

import known as objects
import match as M
import nights
from fetch import HERE, check_lock, listed

CODE = {"Boyden": "074", "Harvard US": "802"}     # observatory codes; Cambridge and Oak Ridge differ by less than an arcsecond for an asteroid
KNOCK = .33         # share of bright stars with a like companion that shows a knock on the mount
FAINT = 14.         # asteroids fainter than this cannot make a point


def fetch(url, form, tries=5):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url+"?"+urllib.parse.urlencode(form), timeout=150) as r:
                return r.status, r.read().decode()
        except OSError:
            time.sleep(8*(k+1))
    return 0, ""


def horizons(name, jd, code, small=";"):
    _, text = fetch("https://ssd.jpl.nasa.gov/api/horizons.api",
                    {"format": "text", "COMMAND": f"'{name}{small}'", "OBJ_DATA": "'NO'", "MAKE_EPHEM": "'YES'", "EPHEM_TYPE": "'OBSERVER'",
                     "CENTER": f"'{code}@399'", "TLIST": f"'{jd:.6f}'", "QUANTITIES": "'1,3'", "ANG_FORMAT": "'DEG'"})
    if "$$SOE" not in text:
        return None
    row = text.split("$$SOE")[1].split("$$EOE")[0].split()
    return [float(v) for v in row[-4:]]         # place in degrees, motion in arcseconds an hour (east times cos dec, north)


def planet(ra, dec, jd, reach=150.):
    """A planet within reach (arcseconds). Astropy's own positions choose it, JPL gives the distance. Asteroid services are often down."""
    t = Time(jd, format="jd")
    for name, number in (("mercury", 199), ("venus", 299), ("mars", 499), ("jupiter", 599), ("saturn", 699), ("uranus", 799), ("neptune", 899)):
        b = get_body(name, t)
        if np.degrees(np.linalg.norm(M.unit(b.ra.deg, b.dec.deg)-M.unit(ra, dec)))*3600 < reach:
            return name, number
    return None


def bodies(ra, dec, jd, code, reach=.12):
    """Known answers are kept in data/bodies.json, failures are asked again."""
    path = HERE/"data"/"bodies.json"
    kept = json.loads(path.read_text()) if path.exists() else {}
    key = f"{ra:.3f} {dec:.3f} {jd:.3f} {code}"
    if key not in kept:
        p = planet(ra, dec, jd)
        if p:
            place = horizons(str(p[1]), jd, code, "")
            gap = np.degrees(np.linalg.norm(M.unit(*place[:2])-M.unit(ra, dec)))*3600 if place else np.nan
            answer = [("planet", p[0], np.nan, gap, np.nan, np.nan)]
        else:
            answer = asked(ra, dec, jd, code, reach)
        if answer is None:
            return None
        kept[key] = answer
        path.write_text(json.dumps(kept))
    return kept[key]


def asked(ra, dec, jd, code, reach):
    """Asteroids and planets brighter than FAINT near a place: number, name, V, distance in arcseconds by JPL, minutes the clock would be off."""
    form = {"-ep": f"{jd:.6f}", "-ra": f"{ra:.5f}", "-dec": f"{dec:.5f}", "-rd": reach, "-mime": "text", "-output": "basic", "-loc": code,
            "-filter": 0, "-objFilter": "111", "-refsys": "EQJ2000"}
    for k in range(5):
        status, text = fetch("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php", form)
        if status == 204:
            return []
        if text.startswith("# Flag: 1"):
            break
        time.sleep(15*(k+1))
    else:
        return None
    out = []
    for row in text.splitlines():
        c = [v.strip() for v in row.split("|")]
        if row.startswith("#") or len(c) < 8 or not re.match(r"-?[0-9.]+$", c[5] or "") or float(c[5]) > FAINT:
            continue
        place = horizons(c[0], jd, code) if c[0].isdigit() else None
        if place is None:
            out.append((c[0], c[1], float(c[5]), float(c[7]), np.nan, np.nan))
            continue
        gap = np.array([((ra-place[0]+180) % 360-180)*np.cos(np.radians(dec)), dec-place[1]])*3600
        speed = np.array(place[2:])
        late = 60*(gap@speed)/(speed@speed) if speed@speed > 100 else np.nan
        out.append((c[0], c[1], float(c[5]), float(np.hypot(*gap)), late, float(np.hypot(*speed))))
    return out


def main(name):
    hits = pd.read_csv(HERE/"results"/f"{name}-points.csv")
    hits = hits[hits.counted].reset_index(drop=True)
    pairs = pd.read_csv(listed(name)).set_index("pair")
    pixel = pd.read_csv(HERE/"results"/f"{name}-pairs.csv").set_index("pair")[["pixel_a", "pixel_b"]].max(axis=1)
    v = M.unit(hits.ra, hits.dec)
    other = nights.Nights(name)
    known, minutes, asteroid, variable, covered, again = [], [], [], [], [], []
    for i, h in hits.iterrows():
        known.append(objects.nebula(v[i], pixel[h.pair]))
        minutes.append(np.nan)
        asteroid.append("")
        variable.append(objects.variable(v[i], min(h.mag_a, h.mag_b), pixel[h.pair]))
        c = other.at(v[i], *{pairs.night[h.pair], pairs.night_b[h.pair] if "night_b" in pairs else pairs.night[h.pair]})
        covered.append(c[0])
        again.append(c[1])
        if not known[-1] and not variable[-1] and c[1] < 2:
            p = pairs.loc[h.pair]
            jd = (pd.Timestamp(p.start_ut)+pd.Timedelta(minutes=p.shared_minutes/2)).to_julian_date()
            b = bodies(h.ra, h.dec, jd, CODE[p.site])
            if b is None:
                asteroid[-1] = "no answer"
            elif b:
                near = min(b, key=lambda x: x[3])
                if not near[3] < max(.7*pixel[h.pair], 30):
                    continue
                asteroid[-1] = f"({near[0]}) {near[1]} V {near[2]:.1f}, {near[3]:.0f}\""
                minutes[-1] = near[4]
    hits["nebula"], hits["variable"], hits["asteroid"], hits["clock_minutes"] = known, variable, asteroid, minutes
    hits["other_nights"], hits["there_again"] = covered, again
    hits["knocked"] = 0.
    catalogue = M.Stars()
    for i in np.flatnonzero((hits.nebula == "") & (hits.variable == "") & (hits.asteroid == "") & (hits.there_again < 2)):
        h = hits.loc[i]
        hits.loc[i, "knocked"] = min(other.knocked(v[i], (h.mag_a+h.mag_b)/2, p, catalogue, int(pairs.night[h.pair][:4])+.5) for p in h.pair.split("-"))
    hits.round(4).to_csv(HERE/"results"/f"{name}-vetted.csv", index=False, lineterminator="\n")
    left = (hits.nebula == "") & (hits.variable == "") & (hits.asteroid == "") & (hits.there_again < 2) & (hits.knocked < KNOCK)
    print(len(hits), "points,", (hits.nebula != "").sum(), "on NGC or IC objects,", ((hits.nebula == "") & (hits.variable != "")).sum(), "on variable stars,",
          (hits.asteroid != "").sum(), "near asteroids or planets,", ((hits.nebula == "") & (hits.variable == "") & (hits.there_again >= 2)).sum(), "there on two or more other nights,", left.sum(), "left")
    print(hits[(hits.nebula == "")].drop(columns=["counted", "px_a", "py_a", "px_b", "py_b"]).round(2).to_string())


if __name__ == "__main__":
    check_lock(sys.argv[1])
    main(sys.argv[1])
