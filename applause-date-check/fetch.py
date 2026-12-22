"""Download exposure times from APPLAUSE DR4 (TAP, no login). One small query per collection."""
import csv
import io
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
URL = "https://www.plate-archive.org/tap/sync"
COLLECTIONS = (101, 102, 103, 105, 106, 107, 108, 109, 110, 111)
FIELDS = "plate_id,exposure_num,object_name,date_orig_start,time_orig_start,ut_start,exptime"


def query(adql, tries=30):
    from astropy.io.votable import parse
    body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "MAXREC": 100000, "QUERY": adql}).encode()
    for _ in range(tries):
        try:
            data = urllib.request.urlopen(URL, body, timeout=170).read()
        except urllib.error.HTTPError as error:
            data = error.read()
        except OSError:
            data = b"connection"
        if b'value="OK"' in data[:4000]:
            return parse(io.BytesIO(data)).get_first_table().to_table()
        if b"connection" not in data:       # a real error, not the overloaded database
            raise SystemExit(data[:800].decode(errors="replace"))
        time.sleep(40)
    raise SystemExit("The archive stayed busy")


def text(v):
    v = v.decode() if isinstance(v, bytes) else v
    return "" if v is None or str(v) in ("--", "nan") else str(v)


if __name__ == "__main__":
    (HERE/"data").mkdir(exist_ok=True)
    for n in COLLECTIONS:
        path = HERE/"data"/f"exposures_{n}.csv"
        if path.exists():
            continue
        t = query(f"SELECT {FIELDS} FROM applause_dr4.exposure WHERE archive_id={n}")
        with path.open("w", newline="", encoding="utf8") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(FIELDS.split(","))
            w.writerows([text(v) for v in row] for row in t)
        print(n, len(t), file=sys.stderr)
        time.sleep(5)
