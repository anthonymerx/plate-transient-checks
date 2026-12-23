"""Control pairs from the frozen lists: the partner plate is swapped for one of the same camera and field from another night. From records only."""
import hashlib

import numpy as np
import pandas as pd

from fetch import HERE


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)], -1)


def swap(t):
    """For each pair, the plate of the same camera as plate_b whose field is nearest, from a night at least two days away. Each plate_b is used once."""
    t = t.reset_index(drop=True)
    camera = t.plate_b.str.rstrip("0123456789")
    day = pd.to_datetime(t.night)
    v = unit(t.ra, t.dec)
    used, rows = set(), []
    for i, p in t.iterrows():
        k = np.flatnonzero((camera == camera[i]) & ((day-day[i]).abs() >= pd.Timedelta(days=2)) & ~t.plate_b.isin(used))
        if not len(k):
            continue
        d = np.degrees(np.arccos(np.clip(v[k]@v[i], -1, 1)))
        j = k[np.argmin(d)]
        if d.min() > np.sqrt(p.area_deg2)/4:
            continue
        used.add(t.plate_b[j])
        rows.append({**p.to_dict(), "pair": p.plate_a+"-"+t.plate_b[j], "plate_b": t.plate_b[j], "minutes_b": t.minutes_b[j],
                     "shared_minutes": min(p.minutes_a, t.minutes_b[j]), "night_b": t.night[j], "apart_deg": round(float(d.min()), 2)})
    return pd.DataFrame(rows).drop_duplicates("pair")


def loose(t):
    """For practice, where few fields repeat: any two plates of different nights whose fields overlap by at least a quarter of the smaller one."""
    p = pd.concat([t[["plate_"+k, "minutes_"+k, "site", "night", "start_ut", "area_deg2", "ra", "dec"]].set_axis(
        ["plate", "minutes", "site", "night", "start_ut", "area_deg2", "ra", "dec"], axis=1) for k in "ab"]).drop_duplicates("plate").reset_index(drop=True)
    day, v = pd.to_datetime(p.night), unit(p.ra, p.dec)
    rows, uses = [], dict.fromkeys(p.index, 0)
    for i in p.index:
        for j in range(i+1, len(p)):
            apart = np.degrees(np.arccos(np.clip(v[i]@v[j], -1, 1)))
            if abs((day[i]-day[j]).days) >= 2 and apart < .5*np.sqrt(min(p.area_deg2[i], p.area_deg2[j])) and max(uses[i], uses[j]) < 3:
                uses[i], uses[j] = uses[i]+1, uses[j]+1
                rows.append({"pair": p.plate[i]+"-"+p.plate[j], "plate_a": p.plate[i], "plate_b": p.plate[j], "kind": "wrong", "site": p.site[i], "night": p.night[i],
                             "start_ut": p.start_ut[i], "minutes_a": p.minutes[i], "minutes_b": p.minutes[j], "shared_minutes": min(p.minutes[i], p.minutes[j]),
                             "area_deg2": min(p.area_deg2[i], p.area_deg2[j]), "ra": p.ra[i], "dec": p.dec[i], "night_b": p.night[j], "apart_deg": round(float(apart), 2)})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    for name in ("tuning", "test"):
        w = (loose if name == "tuning" else swap)(pd.read_csv(HERE/f"pairs-{name}.csv"))
        text = w.to_csv(index=False, lineterminator="\n")
        (HERE/f"wrong-nights-{name}.csv").write_bytes(text.encode())
        print(name, len(w), "control pairs, summed area times hours %.0f" % (w.area_deg2*w.shared_minutes/60).sum(), "SHA-256", hashlib.sha256(text.encode()).hexdigest())
