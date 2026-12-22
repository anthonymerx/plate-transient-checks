"""Compare the archive's UT with the logged night, collection by collection."""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
NAMES = {101: "Lippert astrograph, Hamburg", 102: "Great Schmidt, Hamburg", 103: "1 m reflector, Hamburg", 105: "AG telescope, Bonn",
         106: "AG telescope, Hamburg", 107: "Double reflector, Hamburg", 108: "ESO telescopes, La Silla",
         109: "Great refractor, Hamburg", 110: "Small Schmidt II, Hamburg", 111: "Schmidt telescope, Hamburg"}
LONGITUDE = {105: 7.068, 108: -70.73}       # east, degrees. All others are at Hamburg, 10.242
RATE = 1.00273790935                        # sidereal per solar time


def sidereal(times, longitude):
    """Mean sidereal time in hours."""
    jd = pd.DatetimeIndex(times).to_julian_date().to_numpy()
    return ((280.46061837+360.98564736629*(jd-2451545)+longitude)/15) % 24


def clock(value):
    try:
        parts = [float(p) for p in str(value).split(":")]
    except ValueError:
        return np.nan
    return parts[0]+parts[1]/60+(parts[2]/3600 if len(parts) > 2 else 0) if len(parts) > 1 else np.nan


def load(n):
    d = pd.read_csv(HERE/"data"/f"exposures_{n}.csv", dtype=str)
    total = len(d)
    lon = LONGITUDE.get(n, 10.242)
    d["night"] = pd.to_datetime(d.date_orig_start.str[:10], errors="coerce")
    d["ut"] = pd.to_datetime(d.ut_start.str[:19], errors="coerce")
    d["clock"] = d.time_orig_start.map(clock)
    d = d.dropna(subset=["night", "ut", "clock"])
    # The log clock is sidereal when it equals the sidereal time of the archive's own UT.
    gap = (d.clock-sidereal(d.ut, lon)+12) % 24-12
    d = d[gap.abs() < .05].copy()
    # The same sidereal time in the night that starts on the logged date: from local noon on.
    noon = d.night+pd.Timedelta(hours=12-lon/15)
    d["logged"] = (noon+pd.to_timedelta(((d.clock-sidereal(noon, lon)) % 24)/RATE, unit="h")).dt.round("s")
    d["days_late"] = (d.ut-d.logged).dt.total_seconds()/86400
    d["late"] = d.days_late.between(.9, 1.1)
    end = d.clock+pd.to_numeric(d.exptime, errors="coerce").fillna(0)/3600*RATE
    d["group"] = np.select([d.clock < 12, (d.clock >= 24) | (end >= 24)], ["starts before 12h", "crosses 24h"], "other")
    d["collection"] = n
    return d.sort_values(["night", "plate_id", "exposure_num"]), total


def summary():
    rows, affected, pairs = [], [], []
    for n in NAMES:
        d, total = load(n)
        row = [n, NAMES[n], total, len(d)]
        for g in ("starts before 12h", "crosses 24h", "other"):
            part = d[d.group == g]
            row += [len(part), int(part.late.sum())]
        rows.append(row)
        affected.append(d[d.late & (d.group != "other")])
        if row[5] < row[4]/2:
            continue
        # Neighbours in one night, less than 45 sidereal minutes apart, one on each side of 0h or 12h.
        for _, night in d.groupby("night"):
            for a, b in zip(night.itertuples(), night.iloc[1:].itertuples()):
                step = (b.clock-a.clock+12) % 24-12
                if 0 < step < .75 and (a.clock < 12) != (b.clock < 12):
                    pairs.append([n, a.plate_id, a.time_orig_start, a.ut, a.group == "crosses 24h", b.plate_id, b.time_orig_start,
                                  b.ut, round(step*60, 1), round((b.ut-a.ut).total_seconds()/3600, 2)])
    names = "collection name exposures sidereal early early_late crossing crossing_late other other_late"
    return (pd.DataFrame(rows, columns=names.split()),
            pd.concat(affected)[["collection", "plate_id", "exposure_num", "date_orig_start", "time_orig_start", "ut_start", "logged", "group"]],
            pd.DataFrame(pairs, columns="collection plate_a clock_a ut_a a_crosses_24h plate_b clock_b ut_b minutes_by_clock hours_by_archive".split()))


if __name__ == "__main__":
    table, affected, pairs = summary()
    (HERE/"results").mkdir(exist_ok=True)
    affected = affected.rename(columns={"logged": "ut_logged_night", "ut_start": "ut_archive"})
    for name, t in (("collections", table), ("affected", affected), ("pairs", pairs)):
        t.to_csv(HERE/"results"/f"{name}.csv", index=False, lineterminator="\n")
    print(table.to_string())
    print("affected exposures", len(affected), "plates", affected.plate_id.nunique(),
          "| before 4 October 1957:", int((affected.date_orig_start.str[:10] < "1957-10-04").sum()))
    print(affected.group.value_counts().to_string())
    split = pairs.hours_by_archive.abs() > 20
    print("neighbours across 0h or 12h:", len(pairs), "| a day apart in the archive:", int(split.sum()),
          "| not, first one crosses 24h:", int((~split & pairs.a_crosses_24h).sum()), "| not, other:", int((~split & ~pairs.a_crosses_24h).sum()))
