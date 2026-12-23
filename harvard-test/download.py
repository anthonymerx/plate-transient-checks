"""Stores the small scans of the test plates without opening them. The steps that read them stay locked until the plan is public.

Later addition of 22 December 2026: the plan was submitted, but ResearchHub had not yet made its page public.
Can be stopped and started again.
"""
import sys
import time

import pandas as pd

import fetch

if __name__ == "__main__":
    t = pd.read_csv(fetch.listed("test"))
    plates = pd.unique(t[["plate_a", "plate_b"]].to_numpy().ravel())
    for turn in range(3):
        left = [p for p in plates if not all(x.exists() for x in fetch.paths(p))]
        size, start = 0, time.time()
        failed = 0
        for n, p in enumerate(left, 1):
            while True:
                try:
                    size += fetch.fetch(p)
                except SystemExit as error:
                    print("  no scan:", p, str(error)[:80], file=sys.stderr, flush=True)
                failed = 0 if all(x.exists() for x in fetch.paths(p)) else failed+1
                if failed < 3:
                    break
                # On 23 December 2026 the service gave out links that had expired hours before. Then only waiting helps.
                print(time.strftime("%d %b %H:%M"), "three failures in a row, next try in 15 minutes", flush=True)
                time.sleep(900)
                failed = 2 if time.time()-start < 86400 else 0
            if n % 100 == 0 or n == len(left):
                print(time.strftime("%d %b %H:%M"), len(plates)-len(left)+n, "of", len(plates), "%.0f MB this run, %.1f s per plate" % (size/1e6, (time.time()-start)/n), flush=True)
    print("stored", sum(all(x.exists() for x in fetch.paths(p)) for p in plates), "of", len(plates), flush=True)
