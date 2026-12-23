"""Where each Harvard camera stood, year by year, from the plate records of three plates a year. Writes data/sites.csv."""
import json
import sys
import time
import urllib.request

import pandas as pd

from fetch import HERE

URL = "https://api.starglass.cfa.harvard.edu/public/plates/p/"


def place(plate):
    for k in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(URL+plate, headers={"User-Agent": "plate-records"}), timeout=60) as r:
                g = json.loads(r.read())
            return (g.get("location") or {}).get("name") or "", g.get("telescope") or ""
        except OSError as error:
            print("  again:", plate, error, file=sys.stderr, flush=True)
            time.sleep(5*(k+1))
    return "no answer", ""


if __name__ == "__main__":
    path = HERE/"data"/"sites.csv"
    r = pd.read_csv(HERE/"data"/"all-pairs.csv")
    t = pd.concat([pd.DataFrame({"plate": r["plate_"+k].str[1:], "start": r["start_"+k]}) for k in "ab"]).drop_duplicates("plate").sort_values("start")
    t["camera"] = t.plate.str.replace(r"\d+$", "", regex=True)
    t["year"] = (1858.877+t.start/365.25).astype(int)
    pick = pd.concat([g.iloc[sorted({0, len(g)//2, len(g)-1})] for _, g in t.groupby(["camera", "year"])])
    rows = []
    for n, p in enumerate(pick.itertuples(), 1):
        site, telescope = place(p.plate)
        rows.append({"camera": p.camera, "year": p.year, "plate": p.plate, "site": site, "telescope": telescope})
        if n % 50 == 0 or n == len(pick):
            pd.DataFrame(rows).to_csv(path, index=False)
            print(n, "of", len(pick), flush=True)
    print(pd.DataFrame(rows).groupby(["camera", "site"]).year.agg(["min", "max", "size"]).to_string())
