"""Faintest magnitude and other records of the plates of chosen camera pairs, from Harvard's public service. No detections."""
import csv
import io
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
API = "https://api.starglass.cfa.harvard.edu/public/dasch/dr7/"


def post(name, body, tries=8):
    data = json.dumps(body).encode()
    for k in range(tries):
        try:
            request = urllib.request.Request(API+name, data, {"Content-Type": "application/json", "Accept": "application/json", "User-Agent": "plate-records"})
            with urllib.request.urlopen(request, timeout=300) as r:
                return json.loads(r.read())
        except urllib.error.HTTPError as error:
            text = error.read()[:300]
            if error.code not in (429, 500, 502, 503, 504):
                raise SystemExit(f"{error.code} {text}")
            print("  again:", error.code, text, file=sys.stderr, flush=True)
        except OSError as error:
            print("  again:", error, file=sys.stderr, flush=True)
        time.sleep(15*(k+1))
    raise SystemExit("Harvard did not answer")


def stamp(mjd):
    return (pd.Timestamp("1858-11-17")+pd.Timedelta(days=mjd)).strftime("%Y-%m-%dT%H:%M:%S+00:00")


def exposures(ra, dec, first, last):
    rows = post("queryexps", {"ra_deg": float(ra) % 360, "dec_deg": float(dec), "midpoint_min": stamp(first), "midpoint_max": stamp(last)})
    return pd.DataFrame(list(csv.DictReader(io.StringIO("\n".join(rows)))))


if __name__ == "__main__":
    print(exposures(*map(float, sys.argv[1:5])).T.to_string())
