# Two-lens test: were pre-Sputnik flashes real?

Anthony Mercer · Plan of 22 December 2026 · Not peer reviewed

From 1914 to 1934 a telescope in Hamburg photographed the same sky through two lenses at once. A real flash of light must be on both plates. A flaw is on one. **[The plan](PLAN.md)** fixes how we test this on 80 pairs of plates. It was written before any of them was used.

## So far: 14 practice pairs

| | |
| --- | ---: |
| Bright spots on one plate only | 10,808 |
| Points on both plates | 14 |
| Of these, known asteroids | 9 |
| Of these, two close stars blurred into one | 5 |
| **Unexplained** | **0** |
| Flashes expected at the rate [Busko](https://arxiv.org/abs/2606.08319) reports | 16.8 |

The rules were set on these pairs, so they are not the result.

## Test plates stay closed

`fetch_sources.py` refuses the 80 test pairs until the plan is posted and its address is in `PLAN-POSTED.txt`. `download.py` has been storing their detections since 22 December 2026, after the plan was submitted and before ResearchHub made its page public. It does not open them, and every step that reads them stays locked. `fetch_gaia_irsa.py` gets the star lists from IRSA, because the queue at GAVO stood still on 23 December 2026. On two practice fields both give the same 157,233 stars, with places equal to 0.1 milliarcseconds. Two crowded fields that IRSA does not finish come in small circles from GAVO's direct queries.

## Reproduce

```sh
python sample.py                  # rebuilds the frozen lists from plate records
python fetch_sources.py tuning    # detections from APPLAUSE, takes hours, resumes where it stopped
python fetch_gaia.py tuning       # stars and galaxies, resumes too
python coincide.py tuning         # points on both plates
python coincide.py tuning wrong   # the same for plates of different nights, as a control
python expect.py tuning           # flashes expected at Busko's rate, and limits
python vet.py tuning              # what each point is: asteroids, other nights, SIMBAD
python score_check.py             # how many real stars the archive's own score rejects
python find_pairs.py              # checks the first list of pairs
sha256sum -c frozen.sha256        # code and lists as named in the plan
python -m unittest test_two_lens
```

Python 3.12 with the [requirements](../palomar-transient-audit/requirements.txt) of the Palomar note. The downloads need about 300 MB and are not in the repository.

## Data

APPLAUSE DR4 ([doi:10.17876/plate/dr.4](https://doi.org/10.17876/plate/dr.4), CC0). Gaia DR3 and OpenNGC through GAVO. The 2MASS extended source catalogue through IRSA. SkyBoT (IMCCE) and JPL Horizons. SIMBAD (CDS). AI assisted with the analysis, code and writing.
