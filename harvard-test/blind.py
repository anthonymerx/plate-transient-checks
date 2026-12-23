"""Blind look at every place with the verdict "flash", from the test and from the wrong nights together.

python blind.py make tuning      writes results/tuning-blind/NNN.png in random order, without names, and a sealed key
python blind.py open tuning      joins results/tuning-blind/marks.csv (number, mark) with the key; refuses while a mark is missing

Marks: star-like on both, or not. Needs matplotlib.
"""
import sys

import numpy as np
import pandas as pd

import sheet
from fetch import HERE, check_lock

SEED = 19401004


def places(name):
    v = pd.read_csv(HERE/"results"/f"{name}-verdicts.csv")
    c = pd.read_csv(HERE/"results"/f"{name}-cutouts.csv")
    return [(name, r.pair, r.ra, r.dec, list(c.file[(c.pair == r.pair) & (c.ra == r.ra) & (c.dec == r.dec) & (c.role != "other")])) for r in v[v.verdict == "flash"].itertuples()]


if __name__ == "__main__":
    step, name = sys.argv[1:]
    check_lock(name)
    folder = HERE/"results"/f"{name}-blind"
    if step == "make":
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        folder.mkdir(exist_ok=True)
        every = places(name)+places("wrong-"+name)
        order = np.random.default_rng(SEED).permutation(len(every))
        for n, k in enumerate(order):
            fig, ax = plt.subplots(1, 2, figsize=(8, 4))
            files = every[k][4] if n % 2 else every[k][4][::-1]
            for a, f in zip(ax, files):
                d = sheet.view(HERE/"data"/"cutouts"/f, every[k][2], every[k][3])
                a.imshow(d, cmap="gray_r", origin="lower", vmin=np.nanpercentile(d, 10), vmax=np.nanpercentile(d, 99.7))
                a.axis("off")
            fig.savefig(folder/f"{n:03d}.png", dpi=80)
            plt.close(fig)
        pd.DataFrame([(n, *every[k][:4]) for n, k in enumerate(order)], columns=["number", "list", "pair", "ra", "dec"]).to_csv(folder/"key.csv", index=False)
        print(len(every), "places")
    else:
        key, marks = pd.read_csv(folder/"key.csv"), pd.read_csv(folder/"marks.csv")
        if set(key.number) != set(marks.number):
            raise SystemExit("mark every place first")
        t = key.merge(marks, on="number")
        t.to_csv(HERE/"results"/f"{name}-look.csv", index=False)
        print(t.groupby(["list", "mark"]).size().to_string())
