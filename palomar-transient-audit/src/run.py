"""Rebuild every table and figure. With --check, compare the tables to the released ones."""
import argparse
import hashlib
import subprocess
import sys

from fetch import verify
from plates import ROOT

STEPS = ("plates.py", "study1.py", "study1_published.py", "study2.py", "study3.py", "added_later.py", "figures.py")


def tables():
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT / "results").glob("*.csv"))
            if p.name != "asteroid_checks.csv"}  # made by asteroids.py, which needs the network


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    verify()
    before = tables()
    for step in STEPS:
        print("==", step, flush=True)
        subprocess.run([sys.executable, str(ROOT / "src" / step)], check=True, stdout=subprocess.DEVNULL)
    after = tables()
    changed = [k for k in after if before.get(k) != after[k]]
    if args.check and (changed or before.keys() != after.keys()):
        raise SystemExit("Tables differ from the released ones: " + ", ".join(changed))
    print(len(after), "tables rebuilt,", len(changed), "changed")
