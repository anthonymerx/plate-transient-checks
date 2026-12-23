# A real flash is on both plates: a test with Harvard's sky patrol, 1911 to 1952

Anthony Mercer, 22 December 2026. Plan for ResearchHub's Project Lost Light, submitted there on 22 December 2026 as [proposal 34106](https://www.researchhub.com/proposal/34106/a-real-flash-is-on-both-plates-a-test-with-harvards-sky-patrol-1911-to-1952). All numbers were fixed before any test plate was opened.

## 1. Abstract

Star-like spots on photographic plates from before Sputnik are read by some as flashes of light and by others as flaws in the plates. A second camera can tell. For decades Harvard photographed the sky with several cameras at once. A flash bright enough for both cameras must be on both plates, at the same place. A flaw is on one.

We test 4,815 pairs of plates from 2,110 nights, 9,408 plates in all. Together the pairs watched 281,000 square degrees times hours of sky, with shared sky counted once. Busko [1] reports 11 flashes on plates of a Hamburg telescope. At that rate our pairs should show about 1,600 of them after all losses, or about 1,000 if flashes come in groups. If we find none, the rate is too high by a factor of about 300 for these years. If we find an excess over chance, it is light from the sky and not a flaw.

378 of the pairs were taken from two places 38 kilometers apart, Cambridge and Oak Ridge. There a flash nearer than about 80,000 kilometers falls on different places on the two plates. That gives its distance, which nobody has measured for such a flash.

Anthony Mercer works alone with public data. AI (Claude) writes code and text under his direction. No ethics approval is needed. Code, lists and results will be public whatever the outcome.

## 2. Introduction

**What is claimed.** VASCO lists over 100,000 one-time spots on Palomar plates [2]. Critics see flaws [3]. Busko found 11 spots on Hamburg plates that share the blur of nearby stars [1].

**Others.** Comparing two plates exposed together is not a new idea. Hill [4] froze a test of 1,321 twin pairs from Heidelberg, about 119,000 square degrees times hours. We proposed one for the Lippert astrograph in Hamburg [5]. Three other plans for this contest use Harvard plates. Shaya [6] looks for sources on only one of two plates of the same night and names pairs from two patrol cameras as an extra without a test. Mitra [7] compares plates of one telescope taken one after the other. Ayers [8] tests single plates against Earth's shadow. We found nobody who looks for the same flash on two Harvard cameras that exposed together, or who measures its distance.

**H1 (primary).** Points brighter than magnitude 12 that are on both plates, and are no known object, outnumber chance.

**H2.** The rate of such points is at least one hundredth of Busko's.

**H3.** On the pairs from two places, points shifted as a light at 5,000 kilometers or farther would be outnumber points shifted the opposite way.

## 3. Methods

### Plates

Harvard's DASCH, Data Release 7 [9]. A pair is two plates of different cameras with lenses of 7 cm or more. Each has one exposure. They ran together for at least 24 minutes and 70% of the shorter exposure, and share at least 5 square degrees. We use the 13 kinds of camera pairs that reach magnitude 13 or deeper on full scans.

- **Practice, 102 pairs, 28 nights.** Whole nights, drawn at random. Every number in this plan is set on them, and they never count.
- **Test, 4,815 pairs, 2,110 nights.** `pairs-test.csv`, SHA-256 `4d6c12c0d46bcc1211552c34abfa5764f78b40bf595b06822de09a32a55ba597`. No plate and no night is in both lists.
- **Code.** Checksums of the code and all lists are in `frozen.sha256`, itself SHA-256 `3090f117724c066181cb1f8b195fd222370a2521e2a74ceb4f9ad52d704eaf58`. It is [published with this plan](https://github.com/anthonymerx/plate-transient-checks/tree/main/harvard-test). Later changes are listed with their reason.

We use Harvard's small scans, 16 by 16 pixels averaged into one, about 1.7 MB per plate instead of 500. One pixel is 17 to 70 arcseconds. On six of the seven practice plates that we checked star by star they still show 84 to 98% of the stars between magnitudes 12 and 13. On the seventh it is 35%.

### Steps

1. **Positions.** Harvard's own fit gives a first position. We fit the plate to the stars again. The practice plates fit to 0.1 to 0.2 pixels. A plate that cannot be fitted, whose time is not known to a quarter of an hour, or that has several exposures is reported and left out.
2. **Brightness.** Each spot is measured against the ring around it. The scale comes from the known stars on the same plate and scatters by 0.3 to 0.6 magnitudes.
3. **Known stars.** The list has 21.8 million stars: ATLAS-REFCAT2, with the Yale and Tycho-2 stars that it lacks. A spot stays only if it is four times brighter than all known stars within 1.6 pixels together, compact, and outside the halo of a very bright star.
4. **Handwriting.** Many plates carry ink. A spot with two or more bright unexplained spots within 12 pixels is dropped.
5. **Two cameras.** What is left must have a partner on the other plate within 1.4 pixels of the coarser scan and 2 magnitudes. We count points brighter than magnitude 12, or than a stricter limit where the shifted plates still show chance points.
6. **Known objects.** Galaxies, nebulae and clusters come from the NGC and IC, variable stars from the GCVS. Asteroids and comets come from SkyBoT, planets from Astropy, and JPL Horizons gives their distance from the point. It must be less than 0.7 pixels or 30 arcseconds. A failed query is asked again until it is answered.
7. **Other nights.** If the small scans show an unexplained spot at the place on two or more other nights, it is a star that the catalogues lack.
8. **Knocks.** A knock on a shared mount leaves second images of bright stars. If a third of the stars like a bright neighbor show an image displaced like the point, the point is dropped.
9. **Sharp cutouts.** For every survivor we fetch full-resolution cutouts of both plates and of three plates from other nights that reach magnitude 13.5. Each is laid over the known stars first, because Harvard's positions can be off by an arcminute. `verdict.py` calls a point a flash if both plates show a spot at least 8 times above the noise, within 12 arcseconds or 0.3 pixels of each other, and no plate of another night shows a third of that strength there. At least two other nights must be usable. Points where that fails are reported as undecided. They count toward the upper limit but not for H1.

A flash seen by three cameras counts once.

### Two places

For the 378 pairs we also look for partners shifted along the line that the clock fixes, for distances from 5,000 kilometers to infinity. The line is tried at seven moments of the exposure. Two controls run with it. The line turned by six other angles sets the brightness limit. The line reversed counts chance. The place of every plate is in `plate-sites.csv`, from Harvard's records. Shifted points are judged by their number alone. Each is then shown as cutouts.

### Controls

- **Chance.** One plate is shifted by 24 fixed offsets of 12 to 28 pixels.
- **Wrong nights.** The partner plate is swapped for one of the same camera and field from another night. A flash cannot be on both. 3,143 combinations, `wrong-nights-test.csv`, SHA-256 `f5d74ed2f2215ec1c770b36e89538a0d426463b29a12957a4e0da5fcd3338aa1`. They go through all steps. Whatever is left there is a fault of the method.
- **Blind look.** Points that `verdict.py` calls flashes, from test and wrong nights together, are shuffled and marked as star-like or not without knowing which is which (`blind.py`). Only star-like ones count.
- **Real lights.** Asteroids and planets brighter than magnitude 12, placed by JPL, must be found (`recall.py`). They also test the clocks.
- **Losses.** Known stars stand in for flashes: the share found on both plates, times the share of sky where a flash would not be hidden by a star, a halo or handwriting.

### Analysis

- **H1.** One-sided Poisson test of the count against chance or wrong nights, whichever is larger. Threshold 0.01.
- **H2.** 95% upper limit on the rate, divided by Busko's.
- **H3.** One-sided test of shifted against reversed points, given their sum. Threshold 0.01.
- **Expected number.** Busko's 11 magnitudes, moved to our exposure times and put through our losses. A flash is short, so on an exposure six times as long it equals a star 1.9 magnitudes fainter. Four of the 11 would be too faint for us on an hour's exposure. From the practice pairs, each kind of camera pair scaled by itself, the test should hold 1,610 (`scale.py`). The 11 flashes come from seven plates. Counted as seven events, the number is 1,030, and H2 uses that one. Both are worked out again from the test plates' own stars.
- **If H1 passes with 20 points or more,** we compare the share inside Earth's shadow at 42,164 kilometers with the share of the coverage there. This is exploratory.

| Outcome | Reading |
| --- | --- |
| H1 passes | Light from the sky made these points. It does not say what they were. |
| H3 passes | Some of them were near Earth, at the distances found. |
| H1 fails, limit below one hundredth of Busko's rate | Flashes like Busko's were at least a hundred times rarer over Harvard's stations, or those on the Hamburg plates are not flashes. |
| H1 fails, limit above that | Undecided. |

### If flashes are real, what could they be?

A real flash need not be anything artificial. We fix now how we would tell the causes apart, so that the explanation is not picked afterwards. These checks are exploratory.

| Cause | How it would show |
| --- | --- |
| Light in the upper air, such as a meteor flying at the camera | Pairs from one place show it if the cameras stood close together. Pairs from two places do not, because at 100 kilometers the shift is many degrees. So the rate differs between the two kinds of pairs. |
| Something thousands of kilometers up, natural or not | Shifted points on the pairs from two places, which gives the distance. If it reflects sunlight, there is none inside Earth's shadow. |
| Flare of a faint red star | A red star in Gaia lies within 5 arcseconds of the place on the sharp cutouts, more often than at eight places an arcminute away. |
| A distant explosion such as a gamma-ray burst | No shift, no star, nothing on other nights. The brightest one known reached magnitude 5 [10]. They are rare, and our coverage equals the whole sky for only seven hours, so we expect none. |
| An impact on the Moon or a planet, or a collision of asteroids | An impact is seen on the body it hits, not elsewhere in the sky. After a collision the asteroid stays bright for days and moves. |
| Cosmic rays and other radiation | They mark each plate for itself, not the same place in the sky on two plates. That is what the chance count measures. |

### What the test cannot see

- Flashes fainter than about magnitude 12 on an hour's exposure. Most of the Palomar spots are fainter.
- Anything after April 1952, and so most of the Palomar survey.
- On the pairs from two places, lights nearer than 5,000 kilometers. On the others it depends on how far apart the cameras stood, which we do not know. At 100 meters, lights nearer than about 200 kilometers would be missed.
- Flashes next to a brighter star. The share of open sky is part of the losses.

## 4. Pilot data

101 of the 102 practice pairs could be used. One has a plate whose time is not known. Together they cover 8,020 square degrees times hours.

| Cameras | Pairs | Coverage | Flashes at Busko's rate | On both plates | By chance |
| --- | ---: | ---: | ---: | ---: | ---: |
| ax + rb | 4 | 1,880 | 2.2 | 4 | 0.12 |
| b + mf | 5 | 93 | 1.3 | 4 | 0.04 |
| b + rb | 4 | 169 | 0.7 | 0 | 0.00 |
| bm + i | 8 | 507 | 6.6 | 55 | 0.12 |
| bm + ir | 4 | 119 | 1.2 | 2 | 0.00 |
| bm + rh | 7 | 1,317 | 8.4 | 14 | 0.04 |
| bm + rl | 9 | 524 | 5.0 | 26 | 0.13 |
| ir + rh | 4 | 146 | 0.8 | 2 | 0.08 |
| ma + rl | 5 | 98 | 0.7 | 0 | 0.04 |
| mc + md | 31 | 1,635 | 10.1 | 31 | 0.58 |
| md + rh | 4 | 350 | 1.1 | 0 | 0.13 |
| mf + rb | 4 | 53 | 0.3 | 1 | 0.00 |
| rh + rl | 12 | 1,129 | 8.5 | 9 | 0.25 |
| **All** | **101** | **8,020** | **46.8** | **148** | **1.5** |

The 148 points:

- 108 are galaxies, nebulae or clusters.
- 5 are bodies of the solar system, blind finds that JPL then placed 1 to 15 arcseconds away: Neptune, (10) Hygiea, (13) Egeria, (23) Thalia and (28) Bellona.
- 4 are variable stars.
- The other 31, at 28 places, are mostly stars that the catalogues lack or list too faint. `verdict.py` finds 26 of the 28 on other nights too. At the other two it finds no matching spot on both plates: a star too weak on one of them, and a small star cluster.
- **None is an unexplained flash.**

**Real lights.** JPL puts 8 asteroids and planets brighter than magnitude 12 on both plates of a usable pair. We found 5. (433) Eros lies next to scratches, (92) Undina beside a star, and (124) Alkeste at V 11.9 was too faint. The expected number counts all three kinds of loss. With their names hidden, `verdict.py` calls all 5 a flash.

**Two places.** 21 pairs gave 1 shifted point, against 2 with the line reversed.

**Wrong nights.** 26 control pairs, 2,767 square degrees times hours, gave 102 points on both plates. 75 are known objects. The other 27, at 21 places, are not flashes: 17 places show the same star on further nights, and at 4 the two sharp cutouts do not agree. The control for practice allows any two cameras on the same field, because few practice fields repeat.

The rules changed while we looked at these pairs, which is why they do not count:

- Bumps in the glow of bright stars gave most of the first points. Spots are now measured against the ring around them.
- REFCAT lacks some stars. We added 112 from the Yale catalogue and 4,102 from Tycho-2.
- The plate labels "BM 2743" and "RH 9892", written in ink, fell on the same sky and gave 24 false shifted points. So spots in clusters are dropped. The first version of that rule also dropped real asteroids next to faint specks. It now counts only bright neighbors.
- The limit of the two-place search was first set by the same count it was compared with. That made chance look like a signal. It now comes from other directions.
- Small scans of turned plates were shifted by up to 0.7 pixels, because scans are not whole multiples of 16 pixels.
- Sharp cutouts were first placed by Harvard's positions alone, and two of the five real bodies failed for that reason.

## 5. Budget and time

No budget. About 16 GB of small scans at 4 seconds each, half a day, and about an hour of computing. Results and paper: spring 2027.

## 6. What we knew beforehand

- We had read the plate records of all pairs, including Harvard's own magnitude limits for a sample of them. No image and no detection of a test plate was opened.
- Other plates of the same fields were opened as comparison for practice points. Test plates were excluded from that.
- We know the practice results above, and that our Lippert practice pairs showed nothing unexplained either. So we expect no flashes at Busko's rate, and we chose the rules knowing that.

## References

1. Busko 2026, [arXiv 2606.08319](https://arxiv.org/abs/2606.08319).
2. Villarroel et al. 2025, [PASP 137, 104504](https://doi.org/10.1088/1538-3873/ae0afe).
3. Watters et al. 2026, [arXiv 2601.21946](https://arxiv.org/abs/2601.21946).
4. Hill 2026, [doi:10.5281/zenodo.24090376](https://doi.org/10.5281/zenodo.24090376).
5. Mercer 2026, [ResearchHub proposal 34105](https://www.researchhub.com/proposal/34105).
6. Shaya 2026, [ResearchHub proposal 33100](https://www.researchhub.com/proposal/33100).
7. Mitra 2026, [ResearchHub proposal 33967](https://www.researchhub.com/proposal/33967).
8. Ayers 2026, [ResearchHub proposal 34073](https://www.researchhub.com/proposal/34073).
9. DASCH DR7, [dasch.cfa.harvard.edu](https://dasch.cfa.harvard.edu/dr7/).
10. Racusin et al. 2008, [Nature 455, 183](https://doi.org/10.1038/nature07270).
