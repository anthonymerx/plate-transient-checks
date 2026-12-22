"""Download the public inputs into data/raw and check them against pinned digests."""
import hashlib
import sys
import urllib.request

from plates import RAW

VASCO = "https://raw.githubusercontent.com/dca-doherty/VASCO-ML/da491087de97de4e024bb6ba4f7dbe850118e64a/data/"
SOURCES = {
    "SurveyPlateList.txt": "https://gsss.stsci.edu/skysurveys/SurveyPlateList.txt",
    "VI_25_nposs.tsv": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=VI/25/nposs&-out.max=unlimited&-out.all",
    "Kp_ap_Ap_SN_F107_since_1932.txt": "https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt",
    "doherty_vasco_catalog_v2.0.0.csv": VASCO + "vasco_catalog_v2.0.0.csv",
    "doherty_merged_validation_data_2.csv": VASCO + "merged_validation_data_2.csv",
    "doherty_poss_i_observing_dates_strict.csv": VASCO + "poss_i_observing_dates_strict.csv",
    "hernandez_plate_times_corrected.csv":
        "https://raw.githubusercontent.com/nichher/poss1-plate-dates/f1e416898c2b006ac80d92f319567cc3c6c75f80/data/plate_times_corrected.csv",
}
DIGESTS = {
    "SurveyPlateList.txt": "df81b0cb5a1d2ead7300e307cd4da4b162e0b21e690b128d07c9d9e04b7e536a",
    "VI_25_nposs.tsv": "311df634c53c7867e0c087c0c1da89a79682ad31e45b29a79bf1e2580b432feb",
    "Kp_ap_Ap_SN_F107_since_1932.txt": "76f10e61c44a8a95d1aeba19fcdbaf5b1dd38073dcad3cd36a5deb9e107dcd57",
    "doherty_vasco_catalog_v2.0.0.csv": "1bcc450108aaad1a50776e3852ccef2b40235dfcc648ba3a35713e5e6f852b2d",
    "doherty_merged_validation_data_2.csv": "7a2e71827bcf3780e71b6121fe923886718d7deb2f661efcbf54e54b887be177",
    "doherty_poss_i_observing_dates_strict.csv": "da600c77bf84184591ac4ce3abbf61e34dcf8b7434534dd1e68a2dcb58b6e7a7",
    "hernandez_plate_times_corrected.csv": "01ddf1ee06cd692d5185ecd8d4b2c2b632ca8d5e324e273e243d7608b7a3e033",
}


def digest(name):
    """SHA-256 of the part that should not change. VizieR stamps the time of the request
    in its comments, and the Kp file grows every day."""
    data = (RAW / name).read_bytes()
    if name.startswith("VI_25"):
        data = b"\n".join(s for s in data.splitlines() if s and not s.startswith(b"#"))
    if name.startswith("Kp_"):
        data = b"\n".join(s for s in data.splitlines() if b"1949" <= s[:4] <= b"1958")
    return hashlib.sha256(data).hexdigest()


def verify():
    bad = [n for n in SOURCES if not (RAW / n).exists() or digest(n) != DIGESTS[n]]
    if bad:
        raise SystemExit("Missing or changed inputs: " + ", ".join(bad))


if __name__ == "__main__":
    RAW.mkdir(parents=True, exist_ok=True)
    for name, url in SOURCES.items():
        if not (RAW / name).exists():
            print("downloading", name)
            request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(request, timeout=300) as r:
                (RAW / name).write_bytes(r.read())
    if "--print" in sys.argv:
        for n in SOURCES:
            print(f'    "{n}": "{digest(n)}",')
    else:
        verify()
        print("All", len(SOURCES), "inputs verified.")
