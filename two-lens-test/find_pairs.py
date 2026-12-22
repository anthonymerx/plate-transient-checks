"""Lippert plates exposed at the same time through different lenses, from plate records only. Checks pairs-lippert.csv.

Uses the exposure times of ../applause-date-check, moved to the logged night where the archive is a day late.
Plates with several exposures appear once per exposure. sample.py removes those.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import fetch_sources

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"applause-date-check"))
SPUTNIK = pd.Timestamp("1957-10-04")


def records(name, adql):
    """Plate records from the archive, kept in data/ after the first time."""
    path = HERE/"data"/f"{name}.csv"
    if not path.exists():
        fetch_sources.query(adql).to_csv(path, index=False, lineterminator="\n")
    return pd.read_csv(path)


def main():
    import dates
    e, _ = dates.load(101)
    e["seconds"] = pd.to_numeric(e.exptime, errors="coerce").fillna(0)
    e = e[(e.seconds >= 120) & (e.logged < SPUTNIK)].sort_values(["logged", "plate_id"]).reset_index(drop=True)
    e["end"] = e.logged+pd.to_timedelta(e.seconds, unit="s")
    lens = records("lenses-101", "SELECT plate_id,ota_name,emulsion FROM applause_dr4.plate WHERE archive_id=101").set_index("plate_id")
    fields = records("fields-101", "SELECT plate_id,ra_icrs,dec_icrs,fov1,fov2,num_gaia_edr3 FROM applause_dr4.solution "
                                   "WHERE archive_id=101 AND solution_num=1")
    fields = fields.sort_values("num_gaia_edr3", ascending=False).drop_duplicates("plate_id").set_index("plate_id")
    rows = []
    for i in range(len(e)):
        j = i+1
        while j < len(e) and e.logged[j] < e.end[i]:
            shared = (min(e.end[i], e.end[j])-e.logged[j]).total_seconds()
            a, b = int(e.plate_id[i]), int(e.plate_id[j])
            if shared >= 60 and a != b and lens.ota_name[a] != lens.ota_name[b] and a in fields.index and b in fields.index:
                rows.append({"shared_seconds": shared, "obj": e.object_name[i], "start_ut": e.logged[i], "plate_a": a, "plate_b": b})
            j += 1
    t = pd.DataFrame(rows)
    for k in "ab":
        t["ota_name_"+k] = t["plate_"+k].map(lens.ota_name)
        for c in fields.columns:
            t[f"{c}_{k}"] = t["plate_"+k].map(fields[c])
    r = np.radians
    t["sep"] = np.degrees(np.arccos(np.clip(np.sin(r(t.dec_icrs_a))*np.sin(r(t.dec_icrs_b))+np.cos(r(t.dec_icrs_a))*np.cos(r(t.dec_icrs_b)) *
                                            np.cos(r(t.ra_icrs_a-t.ra_icrs_b)), -1, 1)))
    t["half"] = t[["fov1_a", "fov2_a", "fov1_b", "fov2_b"]].min(axis=1)/2
    return t[t.sep < t.half].reset_index(drop=True)


if __name__ == "__main__":
    t = main()
    print(len(t), "rows,", len(t.drop_duplicates(["plate_a", "plate_b"])), "pairs of plates")
    # The frozen list is not written again: where two plates start in the same second, their order in it was arbitrary.
    frozen = pd.read_csv(HERE/"pairs-lippert.csv")
    same = [sorted(zip(x[["plate_a", "plate_b"]].min(axis=1), x[["plate_a", "plate_b"]].max(axis=1), x.shared_seconds)) for x in (t, frozen)]
    print("same pairs and shared times as pairs-lippert.csv:", same[0] == same[1])
