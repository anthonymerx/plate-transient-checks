# Thousands of plate dates in APPLAUSE are one day late

Anthony Mercer · 21 December 2026 · Exploratory check, not peer reviewed

[APPLAUSE](https://www.plate-archive.org/) holds digitized photographic plates from observatories in Germany and elsewhere. Its fourth data release gives a Universal Time for each exposure. **For 5,149 exposures on 3,126 plates that time is one day too late.** Of these, 4,047 were taken before Sputnik, the period used in searches for unexplained flashes. Anyone who compares these plates with events on a given date will be off by a day.

## How it shows

Two plates from the double reflector in Hamburg, night of 8 December 1950:

| Plate | Clock in the log | Archive, UT |
| --- | --- | --- |
| 62954 | 23:49 | 8 December, 18:00 |
| 62955 | 00:01 | **9** December, 18:08 |

They were taken 12 minutes apart. The clock in the log is sidereal, the star time used at telescopes. It passes 24:00 at any hour, here in the early evening. The archive reads a time before 12:00 as "after midnight" and adds a day. That is right for ordinary clocks and wrong for sidereal ones.

On 3 March 1951 the archive even runs backwards: plate 63058 is stamped 5 March, 00:30, and the next one, 63059, 4 March, 01:12.

## Which plates

Exposures with a sidereal clock time, and how many are a day late:

| Collection | Starts before 12:00 | Crosses 24:00 | All others |
| --- | ---: | ---: | ---: |
| 107 Double reflector, Hamburg | **745 of 745** | 26 of 27 | 0 of 1,618 |
| 108 ESO telescopes, La Silla | **725 of 725** | 55 of 56 | 0 of 443 |
| 109 Great refractor, Hamburg | **955 of 956** | 68 of 69 | 8 of 1,115 |
| 110 Small Schmidt II, Hamburg | **176 of 178** | 5 of 5 | 3 of 284 |
| 111 Schmidt telescope, Hamburg | **1,235 of 1,238** | 39 of 40 | 2 of 644 |
| 101 Lippert astrograph, Hamburg | 0 of 5,801 | 314 of 417 | 1 of 7,525 |
| 102 Great Schmidt, Hamburg | 10 of 3,093 | 96 of 107 | 19 of 3,294 |
| 103 1 m reflector, Hamburg | 1 of 5,021 | 645 of 777 | 59 of 4,455 |
| 105 AG telescope, Bonn | 0 of 716 | 18 of 18 | 0 of 698 |
| 106 AG telescope, Hamburg | 0 of 2,619 | 36 of 37 | 2 of 2,353 |

Five collections have the full error. In the other five, exposures that run through sidereal midnight are affected and early clock times are right. So the archive has converted most sidereal times correctly, and the full error is confined to some collections. The remaining collections log ordinary time or no time at all, apart from about 110 exposures.

**Test on neighbors.** In the five collections, 91 pairs of plates were taken less than 45 minutes apart on either side of 0:00 or 12:00. The archive puts 66 of them a day apart. In the other 25 the first plate crosses midnight and is a day late as well. There are no exceptions.

**Test on asteroids.** An asteroid moves 5 to 20 arcminutes a day, so the plates themselves record the date. We chose the brightest suitable asteroid for each plate before looking, then searched the archive's own list of detections at both positions. The [rules](PROTOCOL.md) were fixed first.

| | Plates | Found where it was on the logged night | Found where the archive's date puts it |
| --- | ---: | ---: | ---: |
| Affected plates | 41 | **15** | **0** |
| Unaffected plates | 8 | 7 | 2 |

For unaffected plates the logged night and the archive agree, and the second position is a day off on purpose. A random position on an affected plate gives a match about 1% of the time. The 15 detections are nine different asteroids, all within 8 arcseconds of the prediction. The other 26 plates show nothing at either place and decide nothing. All 15 come from collections 110 and 111. Only one affected plate of 107 qualified, with no detection, and none of 108 or 109. For those three the evidence is the neighbor test, and for 108 also the next one. [All plates](results/asteroids.csv)

**Test on someone else's measurements** (added after the result). In October 2026 Damian Faye [measured plate clocks](https://github.com/damianfye/applause-plate-clocks) from asteroids on some 3,600 APPLAUSE plates. That project found other errors, such as Tautenburg plates that are one hour off. It looks up to three hours either side of the archive's time, so a plate dated a day late should give it no clock. In the five collections it expected an asteroid on 117 plates:

| | Plates | Clock measured |
| --- | ---: | ---: |
| On our list of affected plates | 40 | **0** |
| Not on the list | 77 | 22 |

If the affected plates were like the others in their collection, a zero would come up about once in 50,000 times. Most of this comes from collections 108 (0 of 15 against 13 of 48) and 111 (0 of 14 against 7 of 15). So 108 now has support from the sky as well. The two groups differ in age and exposure, which could explain part of the gap.

**Cause.** The archive's software is public. In [PyPlate](https://github.com/astrotuvi/pyplate), the step that converts sidereal time already searches forward from noon of the logged date. A step before it adds a day for times after midnight, without checking the kind of clock. Running that function on 2,000 exposures from five collections gives the archive's own times for 1,988 of them. With the extra step skipped for sidereal clocks, all 2,000 fall in the logged night. Reported on 21 December as [issue 10](https://github.com/astrotuvi/pyplate/issues/10).

**Found more than once.** After publishing this note we read Jeffrey Valle's [plan](https://www.researchhub.com/proposal/33145/strict-selection-and-dual-scan-verification-of-transient-candidates-in-european-plate-archives-before-1957) for Project Lost Light, posted on 29 October 2026. On 22 December it said that exposures APPLAUSE dates one sidereal day late are moved back to the right night, and that this was tested on asteroids. We do not know when that line was added. We had no contact and did not know of it.

## Using the plates

[affected.csv](results/affected.csv) lists every exposure with the archive's time and the time for the logged night. The difference is 23 hours 56 minutes, because a given sidereal time comes four minutes earlier each day. Check the clock before correcting: this applies only where the log used sidereal time.

An example of why it matters: Busko's [paper on Hamburg transients](https://arxiv.org/abs/2606.08319) takes its dates from the archive. Eight of its 12 plates are affected. [More on those](../hamburg-transient-check/README.md).

## Limits

- "Late" means later than the logged night, taking the night to run from noon to noon at the observatory. If a log used the date of the following morning, the true date would differ. The neighbor test does not depend on this.
- The clock is called sidereal when it agrees with the sidereal time of the archive's own UT to three minutes.

## Reproduce

```sh
python fetch.py     # only if data/ is missing: ten small queries, the archive is often busy
python dates.py     # writes the tables in results/
python test_dates.py
python asteroids.py 65812 69878     # checks two of the plates again
python outside_check.py     # compares the list with Faye's clocks
```

Python 3.12 with NumPy, pandas and Astropy. Data: APPLAUSE DR4, [doi:10.17876/plate/dr.4](https://doi.org/10.17876/plate/dr.4). AI assisted with the analysis.
