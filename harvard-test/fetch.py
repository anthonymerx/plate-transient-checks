"""Small scans (16 x 16 pixels averaged, about 1.7 MB) and plate records from Harvard's public service.

python fetch.py tuning
python fetch.py test       refuses until PLAN-POSTED.txt holds the public address of the plan
"""
import json
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

import depth

HERE = Path(__file__).resolve().parent


def check_lock(name):
    """No test plate is opened before the plan is public."""
    posted = HERE/"PLAN-POSTED.txt"
    if name not in ("tuning", "wrong-tuning") and not (posted.exists() and "http" in posted.read_text()):
        raise SystemExit("Locked: post the plan first and put its address in PLAN-POSTED.txt")


def listed(name):
    """The frozen list of pairs of a run: tuning, test, or the control pairs wrong-tuning and wrong-test."""
    return HERE/(f"wrong-nights-{name[6:]}.csv" if name.startswith("wrong-") else f"pairs-{name}.csv")


def paths(plate):
    return HERE/"data"/"scans"/f"{plate}.fits.fz", HERE/"data"/"records"/f"{plate}.json"


def fetch(plate):
    image, record = paths(plate)
    if image.exists() and record.exists():
        return 0
    answer = depth.post("mosaic_package", {"plate_id": plate, "binning": 16})
    for p in (image, record):
        p.parent.mkdir(parents=True, exist_ok=True)
    for k in range(5):
        try:
            request = urllib.request.Request(answer["baseFitsUrl"], headers={"User-Agent": "plate-records"})
            with urllib.request.urlopen(request, timeout=120) as r:
                data = r.read()
            if len(data) == answer["baseFitsSize"]:
                break
        except OSError as error:
            print("  again:", plate, error, file=sys.stderr, flush=True)
        time.sleep(5*(k+1))
    else:
        print("  failed:", plate, file=sys.stderr, flush=True)
        return 0
    record.write_text(json.dumps(answer["metadata"]))
    part = image.with_suffix(".part")
    part.write_bytes(data)
    part.rename(image)
    return len(data)


if __name__ == "__main__":
    name = sys.argv[1]
    check_lock(name)
    t = pd.read_csv(HERE/f"pairs-{name}.csv")
    total, start = 0, time.time()
    plates = pd.unique(t[["plate_a", "plate_b"]].to_numpy().ravel())
    for n, p in enumerate(plates, 1):
        try:
            total += fetch(p)
        except SystemExit as error:
            print("  no scan:", p, error, file=sys.stderr, flush=True)
        if n % 25 == 0 or n == len(plates):
            print(time.strftime("%H:%M"), n, "of", len(plates), "%.0f MB, %.1f s per plate" % (total/1e6, (time.time()-start)/n), flush=True)
