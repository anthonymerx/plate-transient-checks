"""Checks on the date comparison. Needs the files from fetch.py."""
import unittest
import warnings

import numpy as np
import pandas as pd

import dates as D

warnings.filterwarnings("ignore")


class Dates(unittest.TestCase):
    def test_sidereal_time_against_astropy(self):
        from astropy.time import Time
        t = pd.date_range("1920-01-01 03:21", "1985-01-01", periods=40)
        ours = D.sidereal(t, 10.242)
        theirs = Time(t.values).sidereal_time("mean", longitude=10.242).hour
        self.assertLess(np.abs((ours-theirs+12) % 24-12).max()*3600, 2)

    def test_logged_night_solution(self):
        """The corrected time has the logged sidereal clock and lies in the logged night."""
        for n in (107, 108, 111):
            d, _ = D.load(n)
            lon = D.LONGITUDE.get(n, 10.242)
            gap = (D.sidereal(d.logged, lon)-d.clock+12) % 24-12
            self.assertLess(gap.abs().max()*3600, 5)
            hours = (d.logged-d.night).dt.total_seconds()/3600+lon/15
            self.assertTrue(hours.between(11.99, 36.01).all())

    def test_published_counts(self):
        t, affected, pairs = D.summary()
        t = t.set_index("collection")
        five = t.loc[[107, 108, 109, 110, 111]]
        self.assertEqual((five.early.sum(), five.early_late.sum()), (3842, 3836))
        self.assertEqual((len(affected), affected.plate_id.nunique()), (5149, 3126))
        self.assertEqual(int((affected.date_orig_start.str[:10] < "1957-10-04").sum()), 4047)
        apart = pairs.hours_by_archive.abs() > 20
        self.assertEqual((len(pairs), int(apart.sum()), int((~apart & ~pairs.a_crosses_24h).sum())), (91, 66, 0))

    def test_asteroid_counts(self):
        t = pd.read_csv(D.HERE/"results"/"asteroids.csv")
        a, c = t[t.affected], t[~t.affected]
        self.assertEqual([len(a), a.night_hit.sum(), a.other_hit.sum()], [41, 15, 0])
        self.assertEqual([len(c), c.night_hit.sum(), c.other_hit.sum()], [8, 7, 2])
        hits = a[a.night_hit]
        self.assertEqual((hits.name.nunique(), set(hits.collection)), (9, {110, 111}))
        self.assertLess(hits.night_distance.max(), 8)

    def test_chance_of_no_clock(self):
        """Hypergeometric by hand: 1 late plate and 1 other with one clock between them gives 1/2 per collection."""
        from outside_check import chance_of_none
        t = pd.DataFrame({"late_plates": [1, 1], "late_with_clock": [0, 0], "other_plates": [1, 1], "other_with_clock": [1, 1]})
        self.assertAlmostEqual(chance_of_none(t), .25)
        t.loc[0, "late_with_clock"], t.loc[0, "other_with_clock"] = 1, 0     # same total, so the same chance
        self.assertAlmostEqual(chance_of_none(t), .25)

    def test_example_plates(self):
        d, _ = D.load(107)
        a, b = (d[d.plate_id == p].iloc[-1 if p == "62954" else 0] for p in ("62954", "62955"))
        self.assertAlmostEqual((b.ut-a.ut).total_seconds()/3600, 24.13, 1)
        self.assertLess((b.logged-a.logged).total_seconds()/60, 13)


if __name__ == "__main__":
    unittest.main()
