# Harvard two-camera test

Harvard photographed the sky with several cameras at once for decades. A real flash of light must be on both plates of such a pair, a flaw only on one. This test looks for flashes on 4,815 pairs from 1911 to 1952. 378 of the pairs come from two places 38 kilometers apart, which would also give the distance of a flash.

**Status: plan submitted, test plates still closed.** It is [proposal 34106](https://www.researchhub.com/proposal/34106/a-real-flash-is-on-both-plates-a-test-with-harvards-sky-patrol-1911-to-1952) on ResearchHub. The [plan](PLAN.md) fixes plates, steps and statistics. On the 101 practice pairs that could be used, 148 points were on both plates. All are explained: galaxies, stars, four asteroids and the planet Neptune. At the rate that Busko reports for Hamburg, about 47 flashes would be expected there. Practice pairs do not count for the result.

## Run it

Python 3.12 with the [requirements](../palomar-transient-audit/requirements.txt) of the Palomar note.

```sh
bash fetch_stars.sh         # star catalogue, 6.3 GB, can resume
python stars.py             # builds the star list
python fetch.py tuning      # small scans, 1.7 MB per plate
python match.py tuning      # points on both plates
python vet.py tuning        # known objects
python cutouts.py tuning    # sharp cutouts of what is left
python verdict.py tuning    # flash or not
python expect.py tuning     # flashes expected at Busko's rate
python scale.py             # the same for the locked test
python recall.py tuning     # are real asteroids found?
```

`match.py`, `vet.py`, `cutouts.py` and `verdict.py` also take `wrong-tuning`, the control with plates of different nights. `fetch.py test` and the other steps refuse the test plates until `PLAN-POSTED.txt` holds the public address of the plan.

`download.py` has been storing the scans of the test plates since 22 December 2026, after the plan was submitted and before ResearchHub made its page public. It does not open them, and every step that reads them stays locked.

The lists are frozen: `sha256sum -c frozen.sha256`. `pairs.py`, `sample.py`, `sites.py`, `plate_sites.py` and `wrong_nights.py` made them from plate records. `pairs.py` needs a table of 630,000 plate records that is not in this repository.

Tests: `python -m pytest test_harvard.py`

## Credit

This work has made use of data provided by Digital Access to a Sky Century @ Harvard (DASCH), which has been partially supported by NSF grants AST-0407380, AST-0909073, and AST-1313370. Work on DASCH Data Release 7 received support from the Smithsonian American Women's History Initiative Pool.

Stars: ATLAS-REFCAT2 ([Tonry et al. 2018](https://doi.org/10.17909/t9-2p3r-7651)), Tycho-2 (Høg et al. 2000, from HEASARC), Yale Bright Star Catalogue. Galaxies and nebulae: [OpenNGC](https://github.com/mattiaverga/OpenNGC). Variable stars: [GCVS](http://www.sai.msu.su/gcvs/). Asteroids and planets: IMCCE's SkyBoT and JPL Horizons.
