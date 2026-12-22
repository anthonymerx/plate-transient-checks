"""Plate log: STScI survey list joined to the Palomar observing log (VizieR VI/25).

VI/25 column Obs is the local EVENING date of the night and ObsE the start of the red
exposure in Pacific Standard Time. All red plates began between dusk and dawn, so
    UT date = evening date + 1 day,   UT hour = PST + 8 (mod 24).
The STScI list gives the same UT hour as a decimal fraction written after a colon
(08:52 means 8.52 h = 08:31), but for most plates it keeps the evening date.
"""
import re
import warnings
from datetime import date, datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
START, END = date(1949, 11, 19), date(1957, 4, 28)  # Bruehl & Villarroel study period
NDAYS = (END - START).days + 1
LONGITUDE = -116.865
ONE = timedelta(days=1)
# Two entries of the log itself are misprinted. Plate numbers run in time order, the
# neighbours on both sides share the date used here, and the logged hour angle fits it.
LOG_ERRATA = {"E673": date(1953, 2, 13),   # printed 1955-02-13, between E672 and E674
              "E1425": date(1955, 5, 16)}  # printed 1955-03-16, between E1424 and E1426


def read_stsci(survey="POSSI-E"):
    lines = (RAW / "SurveyPlateList.txt").read_text(encoding="utf-16").splitlines()
    spans = [m.span() for m in re.finditer(r"-+", lines[1])]
    keys = [lines[0][a:b].strip() for a, b in spans]
    rows = []
    for line in lines[2:]:
        row = {k: line[a:b].strip() for k, (a, b) in zip(keys, spans)}
        if row.get("Survey") != survey:
            continue
        m = re.match(r"(\d{4}-\d\d-\d\d)T(\d\d):(\d\d)", row["UTobservation"])
        rows.append(dict(region=row["Region"], label=row["plateLabel"], plate_id=row["plateID"],
                         ra=float(row["RightAscension"]), dec=float(row["Declination"]),
                         listed_date=date.fromisoformat(m[1]), ut_hour=int(m[2]) + int(m[3]) / 100))
    return pd.DataFrame(rows)


def read_log():
    lines = [s for s in (RAW / "VI_25_nposs.tsv").read_text().splitlines() if s and s[0] != "#"]
    head = lines[0].split("\t")
    rows = []
    for line in lines[3:]:
        r = dict(zip(head, (v.strip() for v in line.split("\t"))))
        if not r["ObsE"] or not r["RA1950"]:
            continue
        h, m = map(int, r["ObsE"].split(":"))
        ra = np.dot([15, 15 / 60, 15 / 3600], [float(v) for v in r["RA1950"].split()])
        d = r["DE1950"].split()
        dec = np.dot([1, 1 / 60, 1 / 3600], [abs(float(v)) for v in d]) * (-1 if d[0][0] == "-" else 1)
        ha = np.nan
        if r["EHA"]:
            a, b = map(int, r["EHA"].split(":"))
            ha = (a + b / 60) * (1 if r["EHAew"] == "W" else -1)
        rows.append(dict(poss=r["POSS"], evening=date.fromisoformat(r["Obs"]), pst=h + m / 60,
                         ra1950=ra, dec1950=dec, ha=ha))
    log = pd.DataFrame(rows)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from astropy.coordinates import FK4, SkyCoord
        import astropy.units as u
        c = SkyCoord(log.ra1950.values * u.deg, log.dec1950.values * u.deg, frame=FK4(equinox="B1950")).icrs
    log["ra"], log["dec"] = c.ra.deg, c.dec.deg
    return log


def separation(ra1, dec1, ra2, dec2):
    a, b, c, d = map(np.radians, (ra1, dec1, ra2, dec2))
    x = np.sin(b) * np.sin(d) + np.cos(b) * np.cos(d) * np.cos(a - c)
    return np.degrees(np.arccos(np.clip(x, -1, 1)))


def sidereal_hour(day, ut_hour):
    """Mean sidereal time at Palomar, good to a second in this era."""
    jd = pd.Timestamp(day).to_julian_date() + ut_hour / 24
    gmst = 18.697374558 + 24.06570982441908 * (jd - 2451545.0)
    return (gmst + LONGITUDE / 15) % 24


def hour_angle_residual(day, ut_hour, ra1950, ha):
    """Logged minus computed start hour angle, minutes. One day early gives about +3.9."""
    ra_date = ra1950 / 15 + 3.07 / 3600 * (pd.Timestamp(day).year - 1950)
    return ((ra_date + ha - sidereal_hour(day, ut_hour) + 12) % 24 - 12) * 60


def galactic_latitude(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    a0, d0 = np.radians(192.85948), np.radians(27.12825)
    return np.degrees(np.arcsin(np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(a - a0)))


def build():
    """One row per STScI red plate, with the matching log entry.

    A match needs the same start time (within 4 minutes, modulo a day) and a field centre
    within 3 degrees. The plate number breaks ties. Dates never enter the matching.
    """
    plates, log = read_stsci(), read_log()
    out = []
    for p in plates.itertuples():
        dt = np.abs((log.pst + 8 - p.ut_hour + 12) % 24 - 12) * 60
        sep = separation(p.ra, p.dec, log.ra.values, log.dec.values)
        number = p.label.replace("ES", "S ").replace("E", "").split()
        same = log.poss.str.replace(" ", "") == "".join(number)
        near = sep < 3
        ok = log[near & (dt < 4)]
        how = "time and position"
        if len(ok) != 1:
            named = log[near & same]
            if len(named) == 1:
                ok, how = named, "number and position"
        if len(ok) == 1:
            m = ok.iloc[0]
            out.append((m.evening, m.pst, m.ha, m.ra1950, how))
        else:
            out.append((None, np.nan, np.nan, np.nan, f"unmatched ({len(ok)})"))
    plates[["evening", "pst", "ha", "ra1950", "match"]] = out
    plates["log_printed"] = plates.evening
    for label, evening in LOG_ERRATA.items():
        plates.loc[plates.label == label, "evening"] = evening
    plates["glat"] = galactic_latitude(plates.ra, plates.dec)
    plates["north"] = plates.dec + 3.3 > 0
    good = plates.evening.notna()
    plates["resid_listed"] = np.nan
    plates["resid_plus1"] = np.nan
    for i in plates.index[good & plates.ha.notna()]:
        r = plates.loc[i]
        plates.loc[i, "resid_listed"] = hour_angle_residual(r.listed_date, (r.pst + 8) % 24, r.ra1950, r.ha)
        plates.loc[i, "resid_plus1"] = hour_angle_residual(r.evening + ONE, (r.pst + 8) % 24, r.ra1950, r.ha)
    return plates


def catalogue_nights():
    """Catalogue sources summed per night, keyed by the local evening date."""
    cat = pd.read_csv(RAW / "doherty_vasco_catalog_v2.0.0.csv")
    p = build()
    p = p[p.region.isin(cat.Name)].set_index("region")
    if len(p) != 635 or p.evening.isna().any():
        raise ValueError("Catalogue plates not all dated")
    centre = p.loc[cat.Name]
    off = separation(cat.RA.values, cat.Dec.values, centre.ra.values, centre.dec.values)
    p["n"] = cat.groupby("Name").size()
    p["n_center"] = cat[off < 2].groupby("Name").size()
    p["n_prob50"] = cat[cat.prob >= 0.5].groupby("Name").size()
    p = p.fillna({"n_center": 0, "n_prob50": 0})
    p["sinb"] = np.abs(np.sin(np.radians(p.glat)))
    nights = p.groupby("evening").agg(total=("n", "sum"), center=("n_center", "sum"),
                                      prob50=("n_prob50", "sum"), plates=("n", "size"), sinb=("sinb", "mean"))
    nights.index = pd.to_datetime(nights.index)
    jd = nights.index.map(pd.Timestamp.to_julian_date).values + 0.5
    nights["lunation"] = np.floor((jd - 2451550.1) / 29.530588853 + 0.5).astype(int)
    return p.reset_index(), nights.sort_index()


def daily_file():
    """Public per-date file from the VASCO-ML repository, study period only."""
    d = pd.read_csv(RAW / "doherty_merged_validation_data_2.csv", parse_dates=["Date"]).set_index("Date")
    if len(d) != NDAYS or d.index[0] != pd.Timestamp(START) or d.index[-1] != pd.Timestamp(END):
        raise ValueError("Unexpected date range")
    return d.rename(columns={"Total_Transients": "T", "Transient_Positive": "any",
                             "Independent_UFOCAT_Sightings_Per_Date": "ufo",
                             "Nuclear_Testing_YN_Window_Plus_Minus_1_Day": "window"})


def main():
    p = build()
    cat = pd.read_csv(RAW / "doherty_vasco_catalog_v2.0.0.csv", usecols=["Name", "NEW_UT"]).drop_duplicates("Name")
    h = pd.read_csv(RAW / "hernandez_plate_times_corrected.csv")
    p = p.merge(cat, left_on="region", right_on="Name", how="left").merge(
        h[["plate", "corrected_time_utc"]], left_on="region", right_on="plate", how="left")
    p["ut_date"] = [None if e is None else e + ONE for e in p.evening]
    p["doherty_v2_date"] = pd.to_datetime(p.NEW_UT, format="ISO8601").dt.date
    p["hernandez_date"] = pd.to_datetime(p.corrected_time_utc).dt.date
    p["in_catalogue"] = p.Name.notna()
    p["ut_start_hour"] = ((p.pst + 8) % 24).round(3)
    cols = ["region", "label", "ra", "dec", "in_catalogue", "listed_date", "evening", "ut_date", "ut_start_hour",
            "match", "resid_listed", "resid_plus1", "doherty_v2_date", "hernandez_date"]
    out = p[cols].round({"resid_listed": 2, "resid_plus1": 2})
    out.to_csv(ROOT / "results" / "plate_dates.csv", index=False, lineterminator="\n")
    c = out[out.in_catalogue]
    print(len(out), "plates;", len(c), "in catalogue")
    early = pd.Series([(a - b).days for a, b in zip(c.ut_date, c.listed_date)])
    print("true minus listed date, days:", early.value_counts().to_dict())
    print("median hour-angle residual, minutes: listed %.2f, corrected %.2f" % (c.resid_listed.median(), c.resid_plus1.median()))
    for who in ("hernandez_date", "doherty_v2_date"):
        bad = c[c[who] != c.ut_date]
        print(who, "differs on", len(bad), bad[["region", "label", "ut_date", who]].values.tolist())


if __name__ == "__main__":
    main()
