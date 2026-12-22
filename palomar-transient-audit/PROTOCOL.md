# Test plan

Written 21 December 2026, before any calculation involving UFO report counts was run.

## What was already known when this was written

- Bruehl and Villarroel (2025) report three results for UFOCAT reports. Among 310 dates with a transient, Spearman rho = 0.138 (p = 0.015) between transients and reports. Over all 2,718 days, a negative binomial model gives 8.5% more transients per additional report (beta 0.081, SE 0.006, p < 0.001). A combined nuclear and report score gives beta 1.073 (SE 0.0834).
- Their reply to Watters et al. (arXiv 2602.15171) restricts the file to 370 observing nights and reports rho = 0.13 (p = 0.011).
- Most published plate dates are one day early (Doherty catalogue v2.0.0, Hernandez 2026). Hernandez has rerun the nuclear tests on corrected dates. The README of that work does not mention UFO reports.
- We had checked nuclear windows against the plate log and had compared the reply's percentages with the plate log. We had looked at the first three rows of the public daily file to learn its columns. Nothing else had been computed from the report counts.

## Study 1. Do more transients appear on nights with more UFO reports?

**Unit.** One Palomar night with at least one of the 635 plates in the public catalogue. Nights are keyed by the local evening date, using corrected plate times.

**Outcome.** log of the total number of catalogued transients on the night.

**Exposure.** log(1 + independent UFOCAT reports) for the calendar date equal to the evening date. Reports carry local dates and most sightings are made in the evening, so this is the pairing with the most real overlap in time.

**Adjustment.** log of the number of plates, and the mean of |sin b| over the plates, where b is the Galactic latitude of the plate centre. Both change the count for reasons unrelated to the sky on that night. One indicator per lunation, so that every comparison is between nights of the same observing run. This removes season, year, Moon phase and slow trends such as the 1952 report wave.

**Primary test.** Two-sided permutation test of the coefficient of the exposure. Report counts are shuffled among nights within the same lunation, 100,000 times, seed 19520719. Threshold 0.05. This is the only primary test.

**Reported with it.** Coefficient, 95% interval from run-clustered standard errors, and the smallest effect detected with 80% power under the same design. The published 8.5% per report is compared with the interval for the slope on the untransformed count.

**Secondary, described and not used to overrule the primary.**

1. Pairing at lags of -3 to +3 days, plus the published date labels.
2. Raw count, and any-report indicator, in place of the log.
3. Transients within 2 degrees of a plate centre. Transients with catalogue score of at least 0.5.
4. Leave out one calendar year at a time.
5. The published statistics recomputed on corrected dates, then with adjustment added one step at a time.

**Calibration of the published tests.** Slide the whole report series by every offset from 45 to 2,673 days, wrapping at the end. No real same-day relation survives. Record how often the published Spearman test and the published negative binomial model still give p < 0.05. A valid test does so about 5% of the time.

## Study 2. The reply's 370-night test

Reproduce the reply's nuclear figures (72.8%, 84.2%, one-tailed p = 0.046) from the public daily file and the public list of observing dates. Then put both sides on the same date convention and repeat. Then restrict to nights that could have produced a catalogued transient.

## Study 3. Geomagnetic storms

Reproduce the dose-response (arXiv 2604.04950, Table 1) and the recovery profile (arXiv 2604.06234, sections 2.2 and 2.3) from the public daily file and the GFZ Kp index. Replace "date with a transient" by "date with a northern plate in the log" and repeat. Then compare storm levels on observed nights only, using counts and the within-lunation permutation test of Study 1.

## Rules

- Every number in the note comes from a table written by the code.
- Results that fail to reproduce are listed, with the difference.
- A null result is reported with its interval and detectable effect. It is not described as proof of no effect.
- Any analysis added after this point is marked as added later.
