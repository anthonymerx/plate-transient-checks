# Asteroid test of APPLAUSE dates

Written 21 December 2026. Known at this point: in five collections of APPLAUSE DR4, exposures logged with a sidereal time before 12:00 have a UT one day later than the logged night. A first try with the asteroid Niobe on two plates of collection 107 found nothing at either date. Few bright Gaia stars are listed in that corner of the plates either, so it decided nothing. No plate of collection 111 has been examined.

## Question

For an affected plate, did the exposure happen on the logged night or a day later, as the archive's UT says?

## Method

1. Take plates of collection 111 (Schmidt telescope, Hamburg) with one exposure, an astrometric solution and a centre within 9 degrees of the ecliptic.
2. For each, take the brightest numbered asteroid from SkyBoT that is within 2.5 degrees of the plate centre on the logged night, is predicted at V 12.5 or brighter, and moves at least 5 arcminutes in a day. Choose it before querying any source.
3. Query the archive's own source list around two positions: the logged night, and the archive's UT.
4. A **hit** is a listed source within 20 arcseconds of the prediction with no Gaia DR3 star brighter than G = 15 within 10 arcseconds of it.
5. **Control A.** The same for plates of collection 111 that are not affected. Here the archive's UT should win.
6. **Control B.** Eight positions 5 arcminutes around each prediction give the rate of chance hits.

## Reading it

The archive's dates are wrong for affected plates if hits on the logged night outnumber hits on the archive's date by at least 5 to 1, with at least 5 hits, and control A favours the archive's UT. A plate with no hit at either position is counted and says nothing.

## Amendment, before any source was queried

Only 3 of 74 plates had a target under rule 2, and collection 111 has no unaffected plate near the ecliptic. So the limit becomes V 14.0, and collections 107, 109 and 110 are added. The search radius is the smaller of 2.5 degrees and 0.35 times the shorter side of the field. Control A uses unaffected plates of all four collections. Everything else stands.
