# Are the Hamburg transients second images of bright stars?

Written 21 December 2026, before any star position was compared with a transient.

## Background

Busko ([arXiv 2606.08319v4](https://arxiv.org/abs/2606.08319)) lists 11 star-like images on plates of the Hamburg double reflector, 1949 to 1953. Each is on one plate of a pair and missing from the other. They show the coma of the telescope, so light made them. Seven lie near the Double Cluster in Perseus and four near M53. Both are fields that were photographed again and again.

## Idea

If the telescope moved while the shutter was open, or a plate was exposed twice, each bright star leaves a second, weaker image. Such images show the right coma. They are missing from the partner plate. On one plate they are all displaced from their stars by the same amount in the same direction.

## Test

Two plates have three transients each: 63054 (4 March 1951) and 63501 (19 April 1953).

1. Take the positions and magnitudes from Table 3 of the paper.
2. Take all Gaia DR3 stars to G = 12 within 3 degrees, moved to the date of the plate. Add Tycho-2 for bright stars that Gaia lacks.
3. For every star within 1.5 degrees of the first transient, take the shift from transient to star. Apply it to the other two. Count a match if each lands within 5 arcseconds of a star.
4. Each star must be brighter than the magnitude given for its transient, or fainter by no more than 0.5. The three differences must agree within 1 magnitude.
5. **Chance rate.** Move the second and third transient by random amounts of 2 to 20 arcminutes and repeat 10,000 times.

A plate supports the idea if at least one shift matches all three and fewer than 1% of random trials do. Shifts below 10 arcseconds are ignored, since they would mean the transient is the star.

**If nothing matches,** a single shift of the whole plate is ruled out for bright stars and that is reported. Reflections inside the telescope do not keep one shift and are not tested here. The five transients that are alone on their plate cannot be tested this way.
