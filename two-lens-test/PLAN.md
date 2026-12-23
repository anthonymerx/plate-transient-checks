# Were pre-Sputnik flashes real? A two-lens test with the Lippert astrograph, 1914 to 1934

Anthony Mercer, 22 December 2026. Plan for ResearchHub's Project Lost Light, submitted there on 22 December 2026 as [proposal 34105](https://www.researchhub.com/proposal/34105/were-pre-sputnik-flashes-real-a-two-lens-test-with-the-lippert-astrograph-1914-to-1934). All numbers were fixed before any test plate was used, except as stated in section 6.

## 1. Abstract

Star-like spots on photographic plates from before Sputnik are read by some as flashes of light and by others as flaws in the plates. A second lens can tell. From 1914 to 1934 the Lippert astrograph in Hamburg exposed plates side by side through different lenses. A flash bright enough for both must be on both plates, at the same place. A flaw is on one.

We test 80 pairs of plates from 55 nights, with 87.6 shared hours and 5,531 square-degree-hours of sky. Busko [1] reports 11 flashes on plates of another Hamburg telescope. At that rate the pairs should hold about 57 flashes that both lenses recover. If we find none, the rate is too high by a factor of more than ten for these years. If we find an excess over chance, it is light from the sky and not a flaw.

Anthony Mercer works alone with public data. AI (Claude) writes code and text under his direction. No ethics approval is needed. Code, lists and results will be public whatever the outcome.

## 2. Introduction

**What is claimed.** VASCO lists over 100,000 one-time spots on Palomar plates [2]. Critics see flaws [3]. Busko found 11 spots on Hamburg plates that share the blur of nearby stars [1].

**Others with the same idea.** The method is not new. Hill [4] froze a test of 1,321 twin pairs from Heidelberg, about 20 times our coverage, with results due on 1 April 2027. Cann [5] registered one for the Bamberg patrol cameras. Sharda [6] reports no flash on 228 Heidelberg plates, but on small areas: the limit, 0.16 to 0.19 flashes per square degree and hour, lies above Busko's rate of 0.024. Three other plans for this contest come close. Haqq Misra [8] includes 114 pairs from two different Hamburg telescopes, among them the Lippert astrograph. Valle [9] looks for confirmation on twin plates from Heidelberg. Carman [10] tests Hamburg plates, Lippert included, against Earth's shadow. We found nobody who compares the lenses of the Lippert astrograph with each other. Our test adds that, asks about the rate itself, and can be checked by one person on one computer.

**H1 (primary).** Points brighter than magnitude 14 that are on both plates, and are no known object, outnumber chance.

**H2 (secondary).** The rate of such points is at least one tenth of Busko's.

## 3. Methods

### Plates

APPLAUSE DR4 [7], archive 101. A pair is two plates on different lenses (Triplet K, Triplet L, Petzval P) that were exposed together for at least one minute and whose centres lie within half a field. Both must have a solved position, a single exposure of two minutes or more, and be direct photographs. Plates logged as doubled, out of focus or tilted are left out. That gives 94 pairs from 110.

- **Tuning, 14 pairs, 11 nights.** Whole nights, drawn at random. Every number in this plan is set on them, and they never count.
- **Test, 80 pairs, 55 nights.** `pairs-test.csv`, SHA-256 `ca20ee70a69b1daa200f0fcd01b96bf1eeb2156fcb6a0b71bfd86559b03b57e3`.
- **Code.** Checksums of the code and all lists are in `frozen.sha256`, itself SHA-256 `2aeec1f8383fd6c2155deb9131ba8ffb4d2b97b35426aa8aad1bf0d472eca8d9`. It is [published with this plan](https://github.com/anthonymerx/plate-transient-checks/tree/main/two-lens-test). Later changes are listed with their reason.

### Steps

1. **Positions.** The archive's own match to Gaia is loose here (half the matches are off by more than 2.8 arcseconds on the first plate we opened). For some scans it is off by up to an arcminute. We fit each scan to Gaia DR3 again, first roughly by areas, then finely. A combination that cannot be fitted is reported and not counted as empty.
2. **Two scans.** Most plates were scanned twice. A feature must be in both scans, which removes dust on the scanner.
3. **Known objects.** We drop anything within 6 arcseconds of a Gaia star brighter than 17 (15 if Gaia has no motion for it), in the halo of a bright star, or on a galaxy or nebula of the 2MASS extended catalogue, the NGC or the IC. For bright images the radius grows.
4. **Two lenses.** What is left on one plate must have a partner on the other within 5 arcseconds (more for bright images) and 1.5 magnitudes. We count points brighter than magnitude 14, or brighter than a stricter limit on speckled plates (see Specks).
5. **Moving objects.** Asteroids and comets come from SkyBoT, and JPL Horizons confirms each position. An object within 10 arcseconds explains the point. We apply this by hand from the table that `vet.py` writes, and publish the table.
6. **Knocks.** Both lenses share a mount. A knock leaves second images of bright stars at the same place on both plates. If at least half of the nearby bright stars show an image displaced like the point, the point is dropped.
7. **Other nights.** A star or galaxy is there on other nights too. We search all plates of the archive for a detection within 8 arcseconds. A point is dropped if at least three plates of other nights have one, and more than five times as many as at eight places an arcminute away. The comparison is needed because some fields were photographed hundreds of times.
8. **Look.** Every survivor is shown as cutouts from all scans. The images do not change the count.

A flash seen by three lenses counts once.

We do not use the archive's score for "star or defect". On the 28 tuning plates a cut at 0.9 rejects between 1% and 57% of the real stars of magnitude 10 to 14, with a median of about 18%, and up to 95% near the edge of a plate (`score_check.py`). The second lens does that work instead.

### Controls

- **Chance.** We shift one plate by 24 fixed offsets of 2 to 6 arcminutes and count again.
- **Specks.** Some plates carry thousands of specks, mostly faint. There the limit moves up in steps of a quarter magnitude until the shifted plates give at most 0.1 chance points. The shifted plates decide that, not the points found. We do not reject images for being small, because a short flash may look sharper than a star [1].
- **Losses.** Known stars stand in for flashes. We count how many are found on both plates with like brightness, by magnitude.
- **Wrong nights.** We pair plates of different nights that show the same field through different lenses, and run the same steps. A flash cannot be on both. The 177 combinations (`wrong-nights-test.csv`, SHA-256 `b8353d16f75ac1662a05392194995b7c9d16bb2aa8d4b44480f0ad5dab17a225`) cover 4,838 square degrees, a little more than the test itself (4,542). Whatever is left there is a fault of the method.

### Analysis

- **H1.** One-sided Poisson test of the count against chance or wrong nights, whichever is larger. Threshold 0.01.
- **H2.** 95% upper limit on the rate, divided by Busko's rate.
- **Expected number.** Busko's 11 magnitudes, moved to our exposure times and put through our losses. A flash is short, so on an exposure three times as long it equals a star 1.2 magnitudes fainter. For the test pairs that gives 57, scaled from the tuning pairs. It is worked out again from the test plates' own stars. The 11 flashes come from only seven plates, so they may arrive in groups. Counted as seven events, the number is 36. We report both, and H2 uses the smaller one.

| Outcome | Reading |
| --- | --- |
| H1 passes | Light from the sky made these points. It does not say what they were. A meteor flying straight at the camera would also leave a point, but far fewer than one in a million is aimed that well. |
| H1 fails, limit below one tenth of Busko's rate | Flashes like Busko's were at least ten times rarer in 1914 to 1934, or those on Busko's plates are not flashes. |
| H1 fails, limit above that | Undecided. |

### What the test cannot see

- Flashes fainter than about magnitude 14 on an hour's exposure. Most of the Palomar spots are fainter.
- Changes between 1934 and the 1950s.
- Lights closer than about 40 kilometers, if the lenses stood a meter apart (we have not found the exact distance). Such a light falls on different places on the two plates, more than our 5 arcseconds apart. So balloons and other things low in the air are missed.
- Flashes that lie on a known star. About 2% of the sky is lost this way on the first pair.

## 4. Pilot data

All 14 tuning pairs, from 1914 to 1934.

| Plates | Night | Limit | On one plate only | On both | By chance | Flashes at Busko's rate | The points on both |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| 170, 171 | 1914-03-23 | 14 | 311 | 2 | 0.00 | 2.6 | (133) Cyrene, (17) Thetis |
| 174, 175 | 1914-04-17 | 14 | 910 | 0 | 0.00 | 2.5 | |
| 176, 177 | 1914-04-17 | 13.25 | 3,061 | 0 | 0.08 | 1.9 | |
| 184, 185 | 1914-04-20 | 14 | 339 | 1 | 0.00 | 3.2 | (349) Dembowska |
| 190, 191 | 1914-04-25 | 12.25 | 1,350 | 0 | 0.04 | 1.2 | |
| 213, 214 | 1914-05-18 | 12 | 1,198 | 0 | 0.04 | 0.4 | |
| 276, 277 | 1916-04-28 | 14 | 23 | 0 | 0.00 | 0.3 | |
| 362, 363 | 1916-10-25 | 14 | 369 | 7 | 0.04 | 2.1 | (241) Germania, (303) Josephina, five blends of two close stars |
| 462, 463 | 1919-04-21 | 14 | 134 | 1 | 0.00 | 0.3 | (737) Arequipa |
| 464, 465 | 1919-04-21 | 14 | 176 | 0 | 0.00 | 0.3 | |
| 489, 490 | 1919-05-20 | 14 | 747 | 0 | 0.00 | 0.2 | |
| 491, 492 | 1919-05-20 | 13.75 | 593 | 0 | 0.08 | 0.2 | |
| 1432, 1433 | 1925-05-16 | 14 | 537 | 0 | 0.00 | 0.5 | |
| 4127, 4128 | 1934-09-12 | 14 | 1,060 | 3 | 0.04 | 1.0 | (371) Bohemia, (408) Fama, (420) Bertholda |
| **All** | | | **10,808** | **14** | **0.33** | **16.8** | **nothing unexplained** |

The nine asteroids lie within 4 arcseconds of their JPL positions, and none of them is there on other nights. The five blends are on 6 to 53 plates of other nights. SkyBoT alone would have missed Thetis, which it puts 45 arcseconds away.

**Wrong nights.** 12 of the 14 combinations could be fitted. They cover 305 square degrees and show no point on both plates, with 0.1 expected by chance. The other two overlap by only a few square degrees.

The rules changed while we looked at these pairs, which is why they do not count:

- Without the galaxy step the first pair gave 48 points. 47 were catalogued galaxies.
- One point was the galaxy NGC 3222, which the 2MASS catalogue leaves out, so we added the NGC and IC.
- One was a star of magnitude 12.6 whose motion Gaia did not measure. It had moved 6 arcseconds since 1914, so such stars now get a radius of 15.
- On plate 176 our brightness scale took faint specks for bright ones. It now rests only on flux ranges where most detections are stars.
- We first left speckled pairs out and then chose a limit for each pair instead.
- The archive's positions for two scans were off by up to an arcminute, so we now look for a rough offset first.

## 5. Budget and time

No budget. The archive's database is often full, so downloads take days to weeks. Test plates: January 2027. Results and paper: spring 2027.

## 6. What we knew beforehand

- We had read the plate records of all pairs, not their detections.
- On 21 December 2026 the detections of plate 170 were downloaded before this plan existed. Nobody had looked at them. That pair was moved to tuning.
- On 22 December 2026 a search for the galaxy NGC 3222 went through the whole archive and so touched four test plates (180, 181, 437, 438), in a circle of 15 arcseconds. Only the number of plates was read. Our steps leave that place out anyway, because it is a known galaxy. Such searches now exclude the test plates.
- 31 of the 213 plates in the first list were used by D. Faye to time plates with asteroids. We have seen those times.
- We published [checks of Busko's plate dates and transients](https://github.com/anthonymerx/plate-transient-checks) on 21 December 2026.

## References

1. Busko 2026, [arXiv 2606.08319](https://arxiv.org/abs/2606.08319).
2. Villarroel et al. 2025, [PASP 137, 104504](https://doi.org/10.1088/1538-3873/ae0afe).
3. Watters et al. 2026, [arXiv 2601.21946](https://arxiv.org/abs/2601.21946).
4. Hill 2026, [doi:10.5281/zenodo.24090376](https://doi.org/10.5281/zenodo.24090376).
5. Cann 2026, [osf.io/ys87q](https://osf.io/ys87q).
6. Sharda 2026, [doi:10.5281/zenodo.25451744](https://doi.org/10.5281/zenodo.25451744).
7. APPLAUSE DR4, [doi:10.17876/plate/dr.4](https://doi.org/10.17876/plate/dr.4).
8. Haqq Misra 2026, [ResearchHub proposal 33127](https://www.researchhub.com/proposal/33127/known-answers-first-pre-sputnik-flashes-on-the-hamburg-plates).
9. Valle 2026, [ResearchHub proposal 33145](https://www.researchhub.com/proposal/33145/strict-selection-and-dual-scan-verification-of-transient-candidates-in-european-plate-archives-before-1957).
10. Carman 2026, [ResearchHub proposal 33947](https://www.researchhub.com/proposal/33947/is-there-an-earth-shadow-deficit-on-pre-sputnik-plates-outside-palomar-a-pre-registered-test-on-the-heidelberg-bruce-plates-19001929-replicated-on-hamburg-bergedorf).
