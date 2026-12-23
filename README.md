# Plate Transient Checks

**Anthony Mercer** · Research notes · 21 December 2026 · Not peer reviewed

Photographic plates from the 1950s show star-like spots that later surveys do not. Some researchers link them to nuclear tests, to UFO reports or to objects in orbit before Sputnik. Every such link rests on knowing **which night a plate was taken**. Three notes check the dates, and then what is left of the claims. The last two are plans of new tests.

| Note | Result |
| --- | --- |
| [Dates in the APPLAUSE archive](applause-date-check/README.md) | 5,149 exposures on 3,126 German plates are dated one day late. Asteroids on the plates confirm the logged night 15 times and the archive's date never. The cause is one step in the archive's public software, [reported here](https://github.com/astrotuvi/pyplate/issues/10). [List with corrected times](applause-date-check/results/affected.csv). |
| [Palomar transients and UFO reports](palomar-transient-audit/README.md) | The link to UFO reports is unproven (p = 0.06), and the published tests also find links after the reports are shifted by weeks or years. The authors' reply to their critics joined two calendars. The link to magnetic storms mostly follows the telescope's schedule. |
| [Transients on Hamburg plates](hamburg-transient-check/README.md) | We expected them to be second images of bright stars from a bumped telescope. No single shift fits. Eight of the 12 plate dates are a day late. No other plate we found can confirm the flashes. |
| [Two-lens test](two-lens-test/README.md) | Plan, written before the test. Plates taken through two lenses at once can tell flashes from flaws. On 14 practice pairs, all 14 points seen by both lenses are known objects. |
| [Harvard two-camera test](harvard-test/README.md) | Plan, written before the test. 4,815 pairs of plates that two cameras took at once, 1911 to 1952. On the practice pairs all 148 points are explained, among them Neptune and four asteroids. |

None of this shows what the spots are.

## If you use APPLAUSE dates

Check whether the plate is in [affected.csv](applause-date-check/results/affected.csv). It gives the archive's time and the time for the logged night. The error affects plates whose log used sidereal time, mainly collections 107 to 111.

## How the notes were made

Test plans were written before the results, and each folder keeps its plan. Checks added later are marked. Failed ideas are reported. AI assisted with the analysis, implementation and writing. Corrections are welcome as issues.

Each folder has its own instructions and tests. They need Python 3.12. The [requirements](palomar-transient-audit/requirements.txt) of the Palomar note cover all of them.

## Credit

The Palomar catalogue and daily file are by [B. Doherty and the VASCO project](https://github.com/dca-doherty/VASCO-ML). The asteroid method follows [N. Hernandez](https://github.com/nichher/poss1-plate-dates). The Hamburg transients are from [I. Busko](https://arxiv.org/abs/2606.08319). Each note credits its sources in full.

- **APPLAUSE DR4** ([doi:10.17876/plate/dr.4](https://doi.org/10.17876/plate/dr.4), CC0). Funding for APPLAUSE has been provided by DFG (German Research Foundation, Grant), Leibniz Institute for Astrophysics Potsdam (AIP), Dr. Remeis Sternwarte Bamberg (University Nuernberg/Erlangen), the Hamburger Sternwarte (University of Hamburg) and Tartu Observatory. Plate material also has been made available from Thüringer Landessternwarte Tautenburg, and from the archives of the Vatican Observatory.
- **Digitized Sky Survey.** The Digitized Sky Surveys were produced at the Space Telescope Science Institute under U.S. Government grant NAG W-2166. The images are based on photographic data obtained using the Oschin Schmidt Telescope on Palomar Mountain and the UK Schmidt Telescope.
- **Gaia, Tycho-2 and VizieR.** This work has made use of data from the European Space Agency mission Gaia and of the VizieR catalogue access tool, CDS, Strasbourg.
- **DASCH.** This work has made use of data provided by Digital Access to a Sky Century @ Harvard (DASCH), which has been partially supported by NSF grants AST-0407380, AST-0909073, and AST-1313370. Work on DASCH Data Release 7 received support from the Smithsonian American Women's History Initiative Pool.
- **SkyBoT.** This research has made use of IMCCE's SkyBoT service.

## Terms

Copyright © 2026 Anthony Mercer where applicable. Original code and tests are available under the [MIT License](LICENSE). The original notes, tables and charts are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Source data and survey images keep their own terms. Please [cite](CITATION.cff) the commit you used.
