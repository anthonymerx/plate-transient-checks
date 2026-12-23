"""Stores the detections of the test plates without opening them. The steps that read them stay locked until the plan is public.

Later addition of 22 December 2026: the plan was submitted, but ResearchHub had not yet made its page public.
Prints plate numbers only, no counts. Can be stopped and started again.
"""
import time

import pandas as pd

import fetch_sources as archive

if __name__ == "__main__":
    pairs = pd.read_csv(archive.HERE/"pairs-test.csv")
    runs = pd.read_csv(archive.HERE/"data"/"solutions.csv").groupby("plate_id").process_id.unique()
    plates = pd.unique(pairs[["plate_a", "plate_b"]].to_numpy().ravel())
    for turn in range(3):
        for p in plates:
            if archive.path_of(p).exists():
                continue
            try:
                archive.fetch(p, sorted(runs[p]))
                print(time.strftime("%d %b %H:%M"), p, "stored,", sum(archive.path_of(q).exists() for q in plates), "of", len(plates), flush=True)
            except SystemExit:
                print(time.strftime("%d %b %H:%M"), p, "failed", flush=True)
    print("stored", sum(archive.path_of(p).exists() for p in plates), "of", len(plates), flush=True)
