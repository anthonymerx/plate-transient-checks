# Palomar transients, UFO reports and the observing log

Anthony Mercer · 21 December 2026 · Exploratory research note, not peer reviewed

Photographic plates taken at Palomar between 1949 and 1957 contain more than 100,000 catalogued star-like spots that later surveys do not show. [Bruehl and Villarroel (2025)](https://doi.org/10.1038/s41598-025-21620-3) reported that these "transients" appear more often around nuclear tests and on days with more UFO reports. The nuclear half of that claim has been retested several times. We found no retest of the UFO half, so this note supplies one. It also checks two later claims that rest on the same daily file.

## Findings

**1. The UFO-report link is unproven, and the published strength does not hold up.** Comparing nights within the same observing run, transients rose with same-evening reports by a factor of 1.12 for each doubling of (1 + reports), 95% interval 0.98 to 1.28, p = 0.060. The test and its 0.05 threshold were [written down first](PROTOCOL.md). The published figure is 8.5% more transients per extra report. Here it is 3.6%, with an interval from -0.6% to 7.9%.

**2. The published UFO tests find links where none can exist.** Slide the report series by 45 days or more and any real same-day link is gone. The published regression still gives p < 0.001 in 68% of 2,629 such data sets. The published correlation gives p < 0.05 in 28%.

**3. The authors' reply to their critics mixed two calendars.** The [reply](https://arxiv.org/abs/2602.15171) reports a nuclear link on 370 observing nights (84.2% against 72.8%, p = 0.046). The list of nights uses the evening date at Palomar. Some of the plates use the next day's date in Universal Time. The join dropped 33 dates holding 7,929 transients. Putting both on one calendar gives 91% or 92% against 82%, one-tailed p = 0.06. What remains comes from nights when only southern fields were photographed, which the catalogue does not cover. Leave those out and the figures are 100% and 98.5% (p about 0.5). The reply also points to nightly counts. Within observing runs, counts near tests are not higher: a factor of 0.90, interval 0.69 to 1.17, p = 0.43 ([added after the plan](results/nuclear_within_lunation.csv)).

**4. The geomagnetic storm results are mostly the telescope's schedule.** [One paper](https://arxiv.org/abs/2604.04950) reports fewer transients after storms, [another](https://arxiv.org/abs/2604.06234) a threefold rebound 25 to 45 days later. Replace "a transient was found" with "a northern plate was taken" and the storm trend is nearly unchanged, with no transient data at all. The number of plates alone rises 2.2 times in the rebound window.

None of this shows what the spots are. It concerns whether their dates line up with something else.

## UFO reports

![Slopes by day offset. Only the same evening stands away from zero, and its interval still reaches it.](figures/ufo_lags.png)

The daily counts come from UFOCAT, as released with the authors' data. The outcome is the total number of catalogued transients on a night, on a log scale. The comparison holds fixed the lunation, the number of plates and how far the fields lie from the Milky Way. Nights are paired with reports by evening date, since reports carry local dates.

- **What survives.** The same evening is the only offset from three days before to three days after with a slope clearly away from zero. That is where a real link would appear. It is also what chance produces about one time in 17.
- **What the design could see.** It had an 80% chance of detecting a factor of 1.18 per doubling of reports. A smaller link could be missed.
- **Where the raw correlation comes from.** Correcting the plate dates strengthens it, from 0.138 to 0.182. Allowing for fields and plates raises it to 0.296. Comparing within calendar years lowers it to 0.165, and within observing runs to 0.073 (nominal p = 0.26). Most of it is shared season and year. [Table](results/ufo_adjustment_steps.csv)
- **Variants.** Results for other offsets, catalogue subsets and left-out years are in [one table](results/ufo_within_lunation.csv). Three of the 20 variants fall below 0.05 before any correction for their number. The planned test decides.

![False alarm rates of the published tests: 68, 80 and 28 percent.](figures/calibration.png)

The false alarms have two causes. Reports and transients both drift slowly over months, so unrelated stretches can match. The regression also fixed the spread of the counts at 1, while the data give about 62. With the spread estimated, the published slope has p = 0.09. [All recomputed values](results/ufo_published_statistics.csv)

A fair next step is the same planned test on another plate archive from the 1950s, with the pairing and threshold fixed in advance.

## Storms

![Two nearly identical curves. One uses transients, the other only the plate log.](figures/storm.png)

| Highest Kp, date and two days before | Dates with a transient | Dates with a northern plate |
| --- | ---: | ---: |
| Below 5 | 202 of 1,175 | 202 of 1,175 |
| 5 | 53 of 453 | 55 of 453 |
| 6 | 37 of 253 | 38 of 253 |
| 7 | 13 of 116 | 13 of 116 |
| 8 to 9 | 1 of 42 | 1 of 42 |

When a northern plate was taken, transients were found on 96% to 100% of dates at every storm level. Within observing runs, nightly counts show no trend with Kp (p = 0.72). The table uses the dates in the published file. With corrected dates the trend in the plate log is weaker (Z = -2.2). Sliding the Kp series gives a trend as strong as the published one in 8% of cases ([added after the plan](results/added_later_calibration.csv)). A [follow-up paper](https://arxiv.org/abs/2604.16470) argues that plates are equally sensitive during storms. That can be true and still miss the cause: on most of the dates counted as having no transient, no plate was taken.

The rebound reproduces exactly: 6 storms, 126 and 2,150 dates, ratio 3.09. It rests on 24 nights and 57 plates. Plates per date account for 2.20 of the 3.09. The rest is a higher mean per plate (228 against 166). The typical night is closer (medians 156 and 141 per plate). Six random dates give a ratio this large 0.8% of the time, so the residue is unusual, but it follows an earlier window that failed and was replaced.

## Dates

Most of the plate times in circulation are a day early. The hour is Universal Time but the date is still the evening before. [Doherty's catalogue v2.0.0](https://github.com/dca-doherty/VASCO-ML) corrected this on 10 December 2026, and [Hernandez](https://github.com/nichher/poss1-plate-dates) confirmed it from asteroids on the plates and reran the nuclear tests. We matched plates to the Palomar log by position and clock time, without using dates, and reached the same dates as v2.0.0 on all 635 plates. [Our table](results/plate_dates.csv) differs from Hernandez's on five.

| Plate | This note and v2.0.0 (UT) | Hernandez table | Evidence |
| --- | --- | --- | --- |
| XE498, E1079 | 1954-06-01 | 1954-04-01 | Asteroids: 9 of 11 found, against 0 of 21. |
| XE128, E673 | 1953-02-14 | 1955-02-14 | Asteroids: 2 of 2, against 0 of 2. Plates E672 and E674 come an hour before and after it in 1953. |
| XE603, E933 | 1954-01-01 | 1953-01-01 | Asteroids: 1 of 4 above 7 sigma and two more at 5 to 6. On the other date 0 of 9, none above 3 sigma, including one of magnitude 15.8. E934 follows an hour later. |
| XE217, E115 | 1950-05-16 | 1952-08-22 | E116 follows 75 minutes later on the same evening. The listed time repeats that of E570. |
| XE098, E1425 | 1955-05-17 | 1955-03-17 | The log starts it at 23:15, between E1424 at 20:43 and E1426 at 00:29 on 16 May. |

![Asteroids appear as trails at the positions for our dates and are absent at the positions for the other dates.](figures/asteroids.png)

The asteroid test follows Hernandez's method. Positions count only where the 1990s survey shows nothing. A hit is a peak of at least 7 sigma within 8 arcseconds. That limit was set after a first look at the images, so judge by the images too. [All checks](results/asteroid_checks.csv) come from [asteroids.py](src/asteroids.py), which needs a network connection. The last two plates have no asteroid bright enough. For XE098 and XE498 the listed hour fits the logged hour angle on Hernandez's date, but it is four hours later than the start time in the log.

**A date that moves toward a UFO case.** The plate with the [triple transient](https://arxiv.org/abs/2310.09035) is usually dated 19 July 1952, 8:52 UT. The log puts the start at 08:31 UT on 20 July, 4:31 a.m. in Washington. Radar contacts in the [first Washington episode](https://en.wikipedia.org/wiki/1952_Washington,_D.C.,_UFO_incident) were reported from 11:40 p.m. on 19 July to 5:30 a.m., so the exposure falls inside it. The published time falls about 19 hours before it. The plate of 27 July moves the other way, to the night after the second episode. Both plates have ordinary transient counts (58th and 60th percentile). Two plates picked for their dates cannot test a link.

## Credit

Watters and colleagues ([arXiv 2601.21946](https://arxiv.org/abs/2601.21946)) first showed that the nuclear test tracks the observing schedule. Hayes ([arXiv 2604.04810](https://arxiv.org/abs/2604.04810)) made the point that every observed night has candidates. Hernandez first ran a schedule-only nuclear test on both date conventions, noted that the 370-date list uses evening dates, and found that the storm trend fades once the year is controlled for. What we did not find elsewhere is the UFO-report retest and its calibration, the source of the reply's figures, the storm results rebuilt from the log, and the five plate dates.

## Limits

- The catalogue is taken as given. It contains many plate defects by its authors' own account.
- UFOCAT dates and duplicates were not checked. A report is counted once per state or country per day.
- The plan was written after reading the published results. It was not registered with a third party.
- The Moon-phase filter in the storm paper is described without its bin count. Eight bins gives exactly the published 2,039 dates, and we used that. Individual cells differ from the published table by up to 6 dates.
- Checks added after the planned ones are kept apart in [added_later.py](src/added_later.py).
- Analysis and drafting were AI-assisted.

## Reproduce

```sh
uv venv --python 3.12 .venv && uv pip install --python .venv/bin/python -r requirements.txt
.venv/bin/python src/fetch.py          # about 19 MB from the public sources, digests checked
.venv/bin/python src/run.py --check    # rebuilds 18 tables and 3 figures in about 30 seconds
.venv/bin/python -m unittest discover tests
```

| Input | Source |
| --- | --- |
| Plate list | [STScI survey plate list](https://gsss.stsci.edu/skysurveys/SurveyPlateList.txt) |
| Palomar observing log | [VizieR VI/25](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=VI/25) |
| Transient catalogue v2.0.0, daily file, 370 dates | [VASCO-ML](https://github.com/dca-doherty/VASCO-ML), MIT License |
| Kp index | [GFZ Potsdam](https://kp.gfz.de/), CC BY 4.0, Matzka et al. (2021), [doi:10.1029/2020SW002641](https://doi.org/10.1029/2020SW002641) |
| Comparison dates | [Hernandez](https://github.com/nichher/poss1-plate-dates), MIT License |

The inputs are downloaded and not redistributed here.
