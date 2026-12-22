# Are the Hamburg transients second images of bright stars?

Anthony Mercer · 21 December 2026 · Exploratory check, not peer reviewed

**No, not through a single shift of the plate.** We expected the opposite.

Ivo Busko ([arXiv 2606.08319](https://arxiv.org/abs/2606.08319)) lists 11 star-like images on Hamburg plates from 1949 to 1953. Each appears on one plate of a pair and not on the other. They show the telescope's coma, so light passed through the optics to make them. All 11 lie in two fields that observers photographed many times: the Double Cluster in Perseus and the cluster M53.

A bumped telescope or a double exposure would produce the same signs. Bright stars would leave weaker second images, with the right coma, on one plate only. On any one plate, all of them would be displaced by the same amount.

## Result

Two plates have three transients each. We looked for one shift that puts all three on bright stars.

| Plate | Stars compared | Shifts that fit | Random trials with a fit | Planted shifts recovered |
| --- | ---: | ---: | ---: | ---: |
| 63054, 4 March 1951 | 5,421 | 0 | 0 of 10,000 | 448 of 500 |
| 63501, 19 April 1953 | 685 | 0 | 0 of 10,000 | 445 of 500 |

The last column shows that the test works. We displaced real stars by a known amount, added position errors, and it found the shift 89% of the time. Dropping the brightness rule and widening the match to 15 arcseconds still gives nothing. That looser check was added after the first result.

None of the six lies on a catalogued star of comparable brightness. The nearest is 45 arcseconds away.

## What the plate log says

We read the archive's records for the 12 plates on 22 December.

- **One exposure each.** The log records a single exposure on every plate, which agrees with the test above.
- **The targets explain the clustering.** The logged objects are h and chi Persei and M53. The transients repeat in two fields because the plates do.
- **All seven Perseus transients were taken through glass filters.** Four plates used a red RG1 filter and four an ultraviolet UG2 filter. Two of those also had a half-platinum filter. Reflections between filter and plate were not tested here. They would need the plates or the scans.
- **Eight of the 12 dates are a day late.** The archive moves the Perseus plates one day forward. The logged nights are 8 December 1950, 7 February 1951 and 3 March 1951. [This is a general error](../applause-date-check/README.md). At the corrected times there is still no known asteroid, planet or comet brighter than magnitude 18.8 within half a degree of any of the 11 transients ([asteroids.py](asteroids.py)), so that part of the paper stands. The night of 7 February lies one day after a US nuclear test, and the archive's 8 February does not count as within a day of one. The plate envelopes we looked at, one for each of the three nights, carry the logged dates in handwriting: [8.12.50](https://www.plate-archive.org/files/DR4/covers/HAM-DR/DR00858_cover.jpg), [7.2.51](https://www.plate-archive.org/files/DR4/covers/HAM-DR/DR00936_cover.jpg) and [3.3.51](https://www.plate-archive.org/files/DR4/covers/HAM-DR/DR00953_cover.jpg).

## No other plate can confirm them

A second telescope pointed at the same spot at the same moment would settle whether a flash was real. We looked for one at the corrected times (added 21 December). In APPLAUSE, telescopes in Hamburg, Bamberg and Tartu were exposing during some of the 12 plates, all of them on other fields. The Harvard and Heidelberg plate lists show no plate of either field at those times. One Harvard plate without a recorded position, adh01794, overlaps 63502, on which no flash was reported.

## What this leaves open

- Reflections inside the telescope do not keep one shift. They were not tested.
- The star list stops at magnitude 12, or 9 for the stars added from Tycho-2.
- Five of the 11 transients are alone on their plate and cannot be tested this way.
- Positions and magnitudes are those in the paper. We have not examined the plates or scans.
- Three transients on a plate within 45 arcseconds, narrower than the stars around them, still need an explanation.

## Reproduce

Rules were [fixed first](PROTOCOL.md). Python 3.12 with NumPy and SciPy.

```sh
python shift.py      # the test
python control.py    # planted shifts and looser limits
python asteroids.py  # known asteroids near the transients, asks SkyBoT
```

Stars are from Gaia DR3 and Tycho-2 through VizieR, saved in `stars_63054.csv` and `stars_63501.csv`. AI assisted with the analysis.
