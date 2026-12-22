"""Is a known asteroid, planet or comet near any of the 11 transients? Added after the first version of the note.

Uses the time of the logged night where the archive is a day late. Positions come from SkyBoT (IMCCE).
"""
import csv
import time
import urllib.parse
import urllib.request
from datetime import datetime, timedelta
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATES = HERE.parent/"applause-date-check"
FAINTEST, RADIUS = 14., .5       # magnitude, degrees
TRANSIENTS = (  # plate, RA, Dec from Table 3 of arXiv 2606.08319v4
    (62525, "13 13 37.4", "+17 13 43"), (62962, "02 17 54.3", "+57 37 30"), (62964, "02 24 06.1", "+57 22 13"),
    (63037, "02 17 24.6", "+57 33 08"), (63038, "02 14 49.7", "+57 33 57"), (63054, "02 28 28.3", "+57 07 55"),
    (63054, "02 19 00.5", "+57 31 53"), (63054, "02 16 49.5", "+57 06 38"), (63501, "13 14 07.1", "+18 08 31"),
    (63501, "13 14 08.8", "+18 08 07"), (63501, "13 14 08.0", "+18 07 47"))


def middle(plate):
    """Middle of the exposure in UT, corrected where the plate is on the list of late dates."""
    with (DATES/"data"/"exposures_107.csv").open(encoding="utf8") as f:
        row = next(r for r in csv.DictReader(f) if int(r["plate_id"]) == plate)
    start, late = row["ut_start"], False
    with (DATES/"results"/"affected.csv").open(encoding="utf8") as f:
        for r in csv.DictReader(f):
            if int(r["plate_id"]) == plate:
                start, late = r["ut_logged_night"], True
    return datetime.fromisoformat(start[:19].replace("T", " "))+timedelta(seconds=float(row["exptime"])/2), late


def julian(t):
    return (t-datetime(2000, 1, 1, 12)).total_seconds()/86400+2451545


def read(status, text):
    """Objects in a SkyBoT answer. Status 204 means that nothing is there. A failed search arrives as an ordinary page
    with the flag -1, so anything without a good flag is an error and not an empty field."""
    if status == 204:
        return []
    if not text.startswith("# Flag: 1"):
        raise ValueError("SkyBoT failed: "+text[:120])
    rows = [[c.strip() for c in s.split("|")] for s in text.splitlines() if s and s[0] != "#"]
    return [r for r in rows if len(r) > 7]


def near(ra, dec, t):
    form = {"-ep": f"{julian(t):.6f}", "-ra": ra, "-dec": dec, "-rd": RADIUS, "-mime": "text", "-output": "basic", "-loc": "029",
            "-filter": 0, "-objFilter": "111", "-refsys": "EQJ2000"}
    for k in range(6):
        try:
            url = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?"+urllib.parse.urlencode(form)
            with urllib.request.urlopen(url, timeout=150) as r:
                return read(r.status, r.read().decode())
        except (OSError, ValueError) as error:
            print("  again:", error)
            time.sleep(20*(k+1))
    raise SystemExit("SkyBoT did not answer. Nothing is shown by that.")


if __name__ == "__main__":
    for plate, ra, dec in TRANSIENTS:
        h, m, s = map(float, ra.split())
        d, dm, ds = map(float, dec[1:].split())
        t, late = middle(plate)
        found = near(15*(h+m/60+s/3600), d+dm/60+ds/3600, t)
        bright = [f"{r[1]} V {r[5]} at {float(r[7])/60:.0f}'" for r in found if r[5] and float(r[5]) <= FAINTEST]
        faint = min((float(r[5]) for r in found if r[5]), default=None)
        print(plate, ra, dec, t, "corrected" if late else "as archived", "| objects within half a degree:", len(found),
              "| brightest:", faint, "| to magnitude 14:", bright or "none")
