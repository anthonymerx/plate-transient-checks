"""A test with real lights: are the asteroids and planets that stood on both plates of a pair found as points?

python recall.py tuning       places from JPL Horizons
"""
import json
import sys

import numpy as np
import pandas as pd

import match as M
from fetch import HERE, check_lock, listed
from vet import fetch

FAINT = 12.
# Numbered asteroids that can come near magnitude 12: the first 200 and later ones that are large or pass close to Earth.
BODIES = [*range(1, 201), 216, 230, 241, 247, 270, 306, 313, 324, 334, 344, 345, 346, 349, 354, 356, 363, 372, 375, 386, 387, 393, 405, 409, 419, 423, 433,
          451, 471, 505, 511, 532, 554, 563, 584, 654, 674, 675, 694, 702, 704, 747, 776, 804, 887, 1036]
PLANETS = {199: "Mercury", 299: "Venus", 499: "Mars", 599: "Jupiter", 699: "Saturn", 799: "Uranus", 899: "Neptune"}


def places(body, times):
    """Name, and right ascension, declination and V of a body at each time, seen from the center of Earth."""
    command = f"'{body}'" if body in PLANETS else f"'{body};'"
    name, out = str(body), {}
    for k in range(0, len(times), 50):
        some = times[k:k+50]
        _, text = fetch("https://ssd.jpl.nasa.gov/api/horizons.api",
                        {"format": "text", "COMMAND": command, "OBJ_DATA": "'NO'", "MAKE_EPHEM": "'YES'", "EPHEM_TYPE": "'OBSERVER'", "CENTER": "'500@399'",
                         "TLIST": "'"+" ".join(f"{t:.5f}" for t in some)+"'", "QUANTITIES": "'1,9'", "ANG_FORMAT": "'DEG'", "CAL_FORMAT": "'JD'", "CSV_FORMAT": "'YES'"})
        if "$$SOE" not in text:
            return None
        for line in text.splitlines():
            if line.startswith("Target body name:"):
                name = line.split(":")[1].split("{")[0].strip()
        for line in text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines():
            c = [x.strip() for x in line.split(",")]
            t = some[int(np.argmin(np.abs(np.array(some)-float(c[0]))))]
            out[f"{t:.5f}"] = [float(c[3]), float(c[4]), float(c[5]) if c[5] not in ("n.a.", "") else 99.]
    return [name, out]


if __name__ == "__main__":
    name = sys.argv[1]
    check_lock(name)
    path = HERE/"data"/f"{name}-bodies.json"
    kept = json.loads(path.read_text()) if path.exists() else {}
    pairs = pd.read_csv(listed(name))
    pairs["jd"] = [(pd.Timestamp(q.start_ut)+pd.Timedelta(minutes=q.shared_minutes/2)).to_julian_date() for q in pairs.itertuples()]
    times = sorted({round(t, 5) for t in pairs.jd})
    for body in [*PLANETS, *BODIES]:
        if str(body) not in kept:
            p = places(body, times)
            if p is None:
                print("no answer:", body, flush=True)
                continue
            kept[str(body)] = p
            path.write_text(json.dumps(kept))
    print(len(kept), "bodies", flush=True)
    points = pd.read_csv(HERE/"results"/f"{name}-points.csv")
    rows_of = pd.read_csv(HERE/"results"/f"{name}-pairs.csv").set_index("pair")
    stars, rows = M.Stars(), []
    for q in pairs.itertuples():
        r = rows_of.loc[q.pair]
        if isinstance(r.left_out, str) or r.area < 1:
            continue
        reach = np.radians(1.5*np.sqrt(r.area/np.pi)+4)
        here = [(b, *kept[b][1][f"{round(q.jd, 5):.5f}"]) for b in kept]
        here = [(kept[b][0], v, ra, dec) for b, ra, dec, v in here if v < FAINT and M.unit(ra, dec)@M.unit(q.ra, q.dec) > np.cos(min(reach, 1.4))]
        if not here:
            continue
        year = int(q.night[:4])+.5
        a, b = M.plate(q.plate_a, stars, year), M.plate(q.plate_b, stars, year)
        pixel = max(a["pixel"], b["pixel"])
        found = points[points.pair == q.pair]
        for body, v, ra, dec in here:
            u = M.unit(ra, dec)
            if not (M.on(a, u[None])[0] and M.on(b, u[None])[0]):
                continue
            d = np.degrees(np.linalg.norm(M.unit(found.ra, found.dec)-u, axis=1))*3600 if len(found) else np.array([])
            k = int(np.argmin(d)) if len(d) else -1
            dark = float(M.light(u[None], a["known"], a["g"], M.R_KNOWN*pixel)[0])
            near = [round(float(p["mag"][i]), 1) if s < M.chord(pixel) else None for p in (a, b) for s, i in [M.cKDTree(p["v"]).query(u)]]
            hit = k >= 0 and d[k] < 1.2*pixel
            rows.append({"pair": q.pair, "body": body, "V": v, "found": hit, "counted": bool(hit and found.counted.iloc[k]), "arcsec": round(d[k]) if hit else None,
                         "known_light": round(dark, 1), "mag_a": near[0], "mag_b": near[1], "limit": r.limit})
            print(rows[-1], flush=True)
    t = pd.DataFrame(rows)
    t.to_csv(HERE/"results"/f"{name}-recall.csv", index=False, lineterminator="\n")
    print(t.groupby(pd.cut(t.V, [-5, 8, 9, 10, 10.5, 11, 11.5, 12, 12.5]), observed=True).agg(bodies=("found", "size"), found=("found", "sum"), counted=("counted", "sum")).to_string())
