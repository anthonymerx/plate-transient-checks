"""Checks on the date handling, the permutation test and the reproduced figures.

Run from the project folder: .venv/bin/python -m unittest discover tests
"""
import sys
import unittest
import warnings
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import plates as P
import study1 as S1
import study1_published as S1P
import study2 as S2
import study3 as S3

warnings.filterwarnings("ignore")


class Dates(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plates = P.build()

    def test_red_exposures_begin_at_night(self):
        h = self.plates.pst.dropna()
        self.assertTrue(((h > 17.5) | (h < 6)).all())

    def test_sidereal_time_matches_astropy(self):
        from astropy.time import Time
        import astropy.units as u
        for day, hour in ((date(1950, 4, 11), 9.65), (date(1955, 11, 16), 6.45)):
            t = Time(pd.Timestamp(day).to_julian_date() + hour / 24, format="jd", scale="ut1")
            self.assertLess(abs(t.sidereal_time("mean", longitude=P.LONGITUDE * u.deg).hour - P.sidereal_hour(day, hour)) * 3600, 2)

    def test_hour_angles_prefer_the_corrected_dates(self):
        p = self.plates
        moved = p[(pd.to_datetime(p.listed_date) == pd.to_datetime(p.evening)) & p.resid_plus1.notna()]
        self.assertGreater(len(moved), 600)
        self.assertGreater(moved.resid_listed.median(), 3)
        self.assertLess(abs(moved.resid_plus1.median()), .6)

    def test_dates_agree_with_catalogue_v2(self):
        t = pd.read_csv(ROOT / "results" / "plate_dates.csv")
        t = t[t.in_catalogue]
        self.assertEqual(len(t), 635)
        self.assertTrue((t.ut_date == t.doherty_v2_date).all())
        self.assertEqual(set(t[t.ut_date != t.hernandez_date].label), {"E115", "E673", "E933", "E1079", "E1425"})

    def test_disputed_plates_fit_their_neighbours(self):
        p = self.plates.set_index("label").evening
        for label, before, after in (("E115", "E113", "E116"), ("E673", "E672", "E674"), ("E933", "E932", "E934"),
                                     ("E1079", "E1078", "E1082"), ("E1425", "E1424", "E1426")):
            self.assertLessEqual(p[before], p[label])
            self.assertLessEqual(p[label], p[after])

    def test_catalogue_is_complete(self):
        _, nights = P.catalogue_nights()
        self.assertEqual(int(nights.total.sum()), 107875)
        self.assertEqual(int(nights.plates.sum()), 635)


class Permutation(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(7)
        self.g = np.repeat(np.arange(40), 6)

    def test_shuffle_stays_inside_groups(self):
        x = self.rng.normal(size=240)
        for row in S1.shuffle_within(x, self.g, 5, self.rng):
            for k in range(40):
                np.testing.assert_allclose(np.sort(row[self.g == k]), np.sort(x[self.g == k]))

    def test_shuffle_handles_unsorted_groups(self):
        g = self.rng.permutation(self.g)
        x = g * 100. + self.rng.random(240)
        for row in S1.shuffle_within(x, g, 3, self.rng):
            np.testing.assert_array_equal(row // 100, g)

    def test_false_positive_rate(self):
        hits = 0
        for i in range(300):
            y = self.rng.normal(size=40)[self.g] * 3 + self.rng.standard_t(4, size=240)
            x = self.rng.normal(size=40)[self.g] * 3 + self.rng.poisson(3, 240)
            hits += S1.fit(y, x, [self.rng.normal(size=240)], self.g, 400, i)["p_perm"] < .05
        self.assertGreater(hits, 4)
        self.assertLess(hits, 28)

    def test_planted_effect_is_recovered(self):
        x = self.rng.normal(size=240)
        y = .5 * x + self.rng.normal(size=40)[self.g] + self.rng.normal(size=240)
        r = S1.fit(y, x, [self.rng.normal(size=240)], self.g, 2000)
        self.assertLess(r["p_perm"], .002)
        self.assertTrue(r["ci_low"] < .5 < r["ci_high"])

    def test_primary_slope_with_independent_code(self):
        import statsmodels.formula.api as smf
        _, n, _ = S1.prepared()
        n = n[n.ufo.notna()].copy()
        n["y"], n["x"], n["lp"] = np.log(n.total), np.log1p(n.ufo), np.log(n.plates)
        m = smf.ols("y ~ x + lp + sinb + C(lunation)", n).fit(cov_type="cluster", cov_kwds={"groups": n.lunation - n.lunation.min()})
        t = pd.read_csv(ROOT / "results" / "ufo_within_lunation.csv").iloc[0]
        self.assertTrue(t.test.startswith("PRIMARY"))
        self.assertAlmostEqual(m.params["x"], t.slope, 4)
        self.assertAlmostEqual(m.bse["x"], t.se_clustered, 3)


class Published(unittest.TestCase):
    def test_negative_binomial_matches_statsmodels(self):
        import statsmodels.api as sm
        d = P.daily_file()
        m = sm.GLM(d["T"].values, sm.add_constant(d.ufo.values.astype(float)), family=sm.families.NegativeBinomial(alpha=1)).fit()
        b, se, _ = S1P.nb_glm(d["T"].values, d.ufo.values)
        self.assertAlmostEqual(b, m.params[1], 5)
        self.assertAlmostEqual(se, m.bse[1], 4)

    def test_trend_statistic(self):
        n, k = [1170, 456, 259, 113, 41], [203, 53, 38, 13, 1]
        x = np.repeat(np.arange(5), n)
        y = np.concatenate([np.r_[np.ones(a), np.zeros(b - a)] for a, b in zip(k, n)])
        self.assertAlmostEqual(S3.trend(n, k)[0], np.corrcoef(x, y)[0, 1] * np.sqrt(len(x)), 6)

    def test_asteroid_table(self):
        t = pd.read_csv(ROOT / "results" / "asteroid_checks.csv")
        near = t.poss2_peak_sigma >= 5
        self.assertTrue((near == (t.seen == "star or field too close")).all())
        self.assertTrue(((t.poss1_peak_sigma >= 7) & ~near).eq(t.seen == "yes").all())
        g = t[~near].groupby(["plate", "date_from"]).seen.agg(lambda s: ((s == "yes").sum(), len(s)))
        self.assertEqual(g.to_dict(), {
            ("E1079", "Hernandez table"): (0, 21), ("E1079", "Palomar log"): (9, 11),
            ("E673", "Hernandez table"): (0, 2), ("E673", "Palomar log"): (2, 2),
            ("E933", "Hernandez table"): (0, 9), ("E933", "Palomar log"): (1, 4)})

    def test_reply_and_storm_figures(self):
        r = pd.read_csv(ROOT / "results" / "reply_370_nights.csv").iloc[0]
        self.assertEqual((r.nights, r.pct_in, r.pct_out), (370, 84.2, 72.8))
        self.assertEqual(round(r.one_tailed_p, 3), .046)
        s = pd.read_csv(ROOT / "results" / "storm_recovery.csv").iloc[0]
        self.assertEqual((s.storms, s.recovery_days, s.quiet_days, s.ratio), (6, 126, 2150, 3.09))


if __name__ == "__main__":
    unittest.main()
