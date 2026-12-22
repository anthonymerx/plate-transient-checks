"""What is at the place of each surviving coincidence? Asteroids, bright neighbours and the modern sky. Prints and saves a table.

python vet.py tuning | test
"""
import io
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

import coincide as C
import fetch_gaia
import fetch_sources as archive


def sky(x, y, ra0, dec0):
    """Inverse of coincide.tangent."""
    x, y = np.radians(x/3600), np.radians(y/3600)
    ra0, dec0 = np.radians([ra0, dec0])
    d = np.cos(dec0)-y*np.sin(dec0)
    return np.degrees(ra0+np.arctan2(x, d)) % 360, np.degrees(np.arctan2(np.sin(dec0)+y*np.cos(dec0), np.hypot(x, d)))


def ask(url, form, tries=5):
    for k in range(tries):
        try:
            return urllib.request.urlopen(url+"?"+urllib.parse.urlencode(form), timeout=120).read().decode()
        except OSError:
            time.sleep(10*(k+1))
    return ""


def skybot(form):
    try:
        with urllib.request.urlopen("https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?"+urllib.parse.urlencode(form), timeout=150) as r:
            return r.status, r.read().decode()
    except OSError:
        return 0, ""


def horizons(name, jd):
    """Position from JPL Horizons for Hamburg-Bergedorf (029), in degrees, or None."""
    text = ask("https://ssd.jpl.nasa.gov/api/horizons.api",
               {"format": "text", "COMMAND": f"'{name};'", "OBJ_DATA": "'NO'", "MAKE_EPHEM": "'YES'", "EPHEM_TYPE": "'OBSERVER'",
                "CENTER": "'029@399'", "TLIST": f"'{jd:.6f}'", "QUANTITIES": "'1'", "ANG_FORMAT": "'DEG'"})
    if "$$SOE" not in text:
        return None
    row = text.split("$$SOE")[1].split("$$EOE")[0].split()
    return float(row[-2]), float(row[-1])


def asteroid(ra, dec, when):
    """Known asteroids brighter than 17 within 3 arcminutes in SkyBoT, then their distance by JPL Horizons.

    SkyBoT alone is not enough: for 24 March 1914 it puts (17) Thetis 44 arcsec from the place JPL gives, and the plates agree with JPL.
    """
    jd = when.to_julian_date()
    form = {"-ep": f"{jd:.6f}", "-ra": f"{ra:.5f}", "-dec": f"{dec:.5f}", "-rd": .05, "-mime": "text", "-output": "basic", "-loc": "029",
            "-filter": 0, "-objFilter": "110", "-refsys": "EQJ2000"}
    for k in range(5):
        status, text = skybot(form)
        if status == 204:       # an empty page with this status means that nothing is there
            return "none"
        if text.startswith("# Flag: 1"):
            break
        time.sleep(20*k)        # a failed search arrives as an ordinary page with the flag -1
    else:
        return "no answer"      # not the same as none: run this again later
    out = []
    for row in text.splitlines():
        c = [v.strip() for v in row.split("|")]
        if row.startswith("#") or len(c) < 8 or not c[5] or float(c[5]) > 17:
            continue
        place = horizons(c[0] if c[0].isdigit() else c[1], jd)
        gap = "not checked" if place is None else "%.0f\" by JPL" % (3600*np.hypot((place[0]-ra)*np.cos(np.radians(dec)), place[1]-dec))
        out.append(f"({c[0]}) {c[1]} V {c[5]}, {float(c[7]):.0f}\" by SkyBoT, {gap}")
    return "; ".join(out) or "none"


def other_nights(ra, dec, night, allowed=None):
    """Is something at this place on plates of other nights? A star or galaxy is, a flash is not.

    Counts plates with a detection within 8 arcsec, and the same at 8 places one arcminute away, because some fields were
    photographed hundreds of times and specks fall everywhere. The locked test plates are left out until the plan is posted.
    """
    try:
        archive.check_lock("test")
        closed = ""
    except SystemExit:
        test = pd.read_csv(C.HERE/"pairs-test.csv")
        closed = f"AND plate_id NOT IN ({','.join(map(str, sorted({*test.plate_a, *test.plate_b})))})"
    t = archive.query("SELECT plate_id,ra_icrs,dec_icrs FROM applause_dr4.source_calib WHERE CONTAINS(POINT('ICRS',ra_icrs,dec_icrs),"
                      f"CIRCLE('ICRS',{ra:.6f},{dec:.6f},{75/3600:.6f}))=1 {closed}")
    if not len(t):
        return "not on other nights (0 plates)"
    ids = ",".join(map(str, sorted(set(t.plate_id))))
    e = archive.query(f"SELECT plate_id,date_orig_start FROM applause_dr4.exposure WHERE plate_id IN ({ids})")
    same = set(e.plate_id[pd.to_datetime(e.date_orig_start.str[:10], errors="coerce").sub(pd.Timestamp(night)).abs() <= pd.Timedelta("1D")])
    t = t[~t.plate_id.isin(same)]
    xy = np.stack([(t.ra_icrs-ra)*np.cos(np.radians(dec)), t.dec_icrs-dec], 1)*3600
    here = t.plate_id[np.hypot(*xy.T) < 8].nunique()
    around = np.mean([t.plate_id[np.hypot(*(xy-[60*np.cos(a), 60*np.sin(a)]).T) < 8].nunique() for a in np.arange(8)*np.pi/4])
    return f"{'ON OTHER NIGHTS' if here >= 3 and here > 5*around else 'not on other nights'} ({here} plates, {around:.1f} at places nearby)"


def simbad(ra, dec, radius=20):
    adql = (f"SELECT main_id,otype,ra,dec,DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra:.6f},{dec:.6f}))*3600 AS sep FROM basic "
            f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},{radius/3600:.6f}))=1 ORDER BY sep")
    form = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode()
    for k in range(4):
        try:
            t = pd.read_csv(io.BytesIO(urllib.request.urlopen("https://simbad.cds.unistra.fr/simbad/sim-tap/sync", form, timeout=60).read()))
            return "; ".join(f"{r.main_id} ({r.otype}) {r.sep:.0f}\"" for r in t.head(3).itertuples())
        except (OSError, pd.errors.ParserError):
            time.sleep(5*(k+1))
    return "no answer"


def main(name):
    hits = pd.read_csv(C.HERE/"results"/f"{name}-coincidences.csv")
    hits = hits[hits.counted]
    pairs = pd.read_csv(C.HERE/f"pairs-{name}.csv").set_index("pair")
    where = pd.read_csv(C.HERE/"data"/"solutions.csv").query("solution_num == 1").groupby("plate_id")[["ra_icrs", "dec_icrs", "fov1"]].first()
    rows = []
    for h in hits.itertuples():
        p = pairs.loc[h.pair]
        a, b = where.loc[p.plate_a], where.loc[p.plate_b]
        small = b if b.fov1 < a.fov1 else a
        x, y = (h.x_a+h.x_b)/2, (h.y_a+h.y_b)/2
        ra, dec = sky(x, y, small.ra_icrs, small.dec_icrs)
        g = fetch_gaia.load(h.pair)
        d = np.hypot(*(C.tangent(g.ra, g.dec, small.ra_icrs, small.dec_icrs)-[x, y]).T)
        near = "; ".join(f"G {g.g[i]:.1f} at {d[i]:.0f}\"" for i in np.argsort(d)[:3])
        light = 10**(-.4*g.g.to_numpy(float))
        middle = pd.Timestamp(p.start_ut)+pd.Timedelta(seconds=p.shared_seconds/2)
        rows.append({"pair": h.pair, "ra": round(ra, 5), "dec": round(dec, 5), "mag_a": h.mag_a, "mag_b": h.mag_b,
                     "gap": round(float(np.hypot(h.x_a-h.x_b, h.y_a-h.y_b)), 1), "elong_a": h.elongation_a, "elong_b": h.elongation_b,
                     "stars_within_15": round(float(-2.5*np.log10(light[d < 15].sum())), 1) if (d < 15).any() else None, "gaia": near,
                     "asteroid": asteroid(ra, dec, middle), "other_nights": other_nights(ra, dec, p.night), "simbad": simbad(ra, dec)})
    t = pd.DataFrame(rows)
    t.to_csv(C.HERE/"results"/f"{name}-vetted.csv", index=False, lineterminator="\n")
    print(t.to_string(index=False) if len(t) else "nothing brighter than the limit")


if __name__ == "__main__":
    main(sys.argv[1])
