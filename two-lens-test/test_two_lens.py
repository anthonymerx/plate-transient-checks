"""Checks on made-up plates, and on the frozen sample. No downloads needed for these."""
import hashlib
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd

import coincide as C
import fetch_gaia
import fetch_sources
import sample
import vet

HALF = 3*3600.
CENTRE = (0.4, 41.)       # close to RA 0 on purpose


def sky(xy):
    """Inverse of coincide.tangent."""
    x, y = np.radians(xy/3600).T
    ra0, dec0 = np.radians(CENTRE)
    d = np.cos(dec0)-y*np.sin(dec0)
    return np.degrees(ra0+np.arctan2(x, d)) % 360, np.degrees(np.arctan2(np.sin(dec0)+y*np.cos(dec0), np.hypot(x, d)))


def plate(rng, stars, g, extra, mag, defects, limit=14.5):
    """Two scans: known stars to the limit, extra points, defects of this plate, and dust that differs between the scans."""
    out = []
    own = rng.uniform(-HALF, HALF, (defects, 2))
    for run in (1, 2):
        dust = rng.uniform(-HALF, HALF, (300, 2))
        k = (g < limit) & (rng.random(len(g)) < .97)
        xy = np.concatenate([stars[k], extra, own, dust])
        m = np.concatenate([g[k], mag, rng.uniform(10, 14, defects+300)])
        # the plate's own distortion, up to 12 arcsec, then measuring errors
        u, v = (xy/HALF).T
        xy = xy+np.stack([4+6*u*v-5*u**3, -3+4*u**2+6*v**3], 1)+rng.normal(0, .5, xy.shape)
        ra, dec = sky(xy)
        flux = 10**(-.4*(m-14)+rng.normal(0, .04, len(m)))*1e4
        out.append(pd.DataFrame({"run": run, "source_id": np.arange(len(xy))+run*10**7, "ra_icrs": ra, "dec_icrs": dec, "flag_clean": 1,
                                 "annular_bin": 3, "isoarea": 50, "flux_max": flux/50, "model_prediction": .99, "sextractor_flags": 0,
                                 "elongation": 1.1, "flux_radius": 3.}))
    return pd.concat(out, ignore_index=True)


def run(a, b, gaia, galaxies=None):
    return C.run("x", C.measure(a, b, gaia, galaxies, CENTRE, HALF), HALF)


class Pipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(3)
        n = 9000
        cls.stars = rng.uniform(-HALF*1.05, HALF*1.05, (n, 2))
        cls.g = np.minimum(17, 17-rng.exponential(1.6, n))
        cls.flash = rng.uniform(-HALF*.9, HALF*.9, (30, 2))
        cls.flash = cls.flash[~C.masked(cls.flash, cls.stars, cls.g)]
        mag = np.full(len(cls.flash), 12.)
        ra, dec = sky(cls.stars)
        cls.gaia = pd.DataFrame({"ra": ra, "dec": dec, "g": cls.g})
        cls.a = plate(rng, cls.stars, cls.g, cls.flash, mag, 400)
        cls.b = plate(rng, cls.stars, cls.g, cls.flash, mag+.3, 400)
        cls.empty = plate(rng, cls.stars, cls.g, cls.flash[:0], mag[:0], 400)
        cls.dim = plate(rng, cls.stars, cls.g, cls.flash, mag+2.2, 400)

    def test_projection(self):
        back = C.tangent(*sky(self.stars), *CENTRE)
        self.assertLess(np.abs(back-self.stars).max(), 1e-3)

    def test_planted_flashes_are_found(self):
        row, hits, _ = run(self.a, self.b, self.gaia)
        d = np.hypot(*(hits[["x_a", "y_a"]].to_numpy()[:, None]-self.flash).transpose(2, 0, 1)).min(0)
        self.assertGreaterEqual((d < 3).sum(), len(self.flash)-2)
        self.assertLess(row["coincidences"]-(d < 3).sum(), 4)
        self.assertLess(row["scatter_a"], 1.2)
        self.assertLess(row["chance"], 2)

    def test_defects_and_dust_do_not_coincide(self):
        row, _, _ = run(self.a, self.empty, self.gaia)
        self.assertGreater(row["unknown_a"], 300)       # hundreds of star-like spots on one plate only
        self.assertLess(row["coincidences"], 4)

    def test_dust_of_one_scan_is_dropped(self):
        row, _, _ = run(self.empty, self.empty, self.gaia)
        self.assertLess(row["unknown_a"], 460)          # 400 defects, not 400 plus 600 specks

    def test_unlike_brightness_is_rejected(self):
        row, _, _ = run(self.a, self.dim, self.gaia)
        self.assertLess(row["coincidences"], 5)

    def test_known_galaxies_are_left_out(self):
        ra, dec = sky(self.flash)
        row, _, _ = run(self.a, self.b, self.gaia, pd.DataFrame({"ra": ra, "dec": dec, "size": 5.}))
        self.assertLess(row["coincidences"], 4)

    def test_star_without_measured_motion(self):
        """A star that has moved 9 arcsec since the plates passes as a flash, unless its missing motion is taken into account."""
        ra, dec = sky(np.concatenate([self.stars, self.flash+[9, 0]]))
        gaia = pd.DataFrame({"ra": ra, "dec": dec, "g": np.append(self.g, np.full(len(self.flash), 12.)), "moved": True})
        self.assertGreater(run(self.a, self.b, gaia)[0]["coincidences"], 15)
        gaia.loc[len(self.stars):, "moved"] = False
        self.assertLess(run(self.a, self.b, gaia)[0]["coincidences"], 4)

    def test_scan_with_wrong_positions(self):
        """The archive places the second scans of plates 213 and 214 up to an arcminute off. They must still fit."""
        bad = self.a.copy()
        k = (bad.run == 2).to_numpy()
        xy = C.tangent(bad.ra_icrs[k], bad.dec_icrs[k], *CENTRE)
        bad.loc[k, "ra_icrs"], bad.loc[k, "dec_icrs"] = sky(xy+[-42, 38]+xy*[4e-4, -3e-4])
        row, hits, _ = run(bad, self.b, self.gaia)
        self.assertLess(row["scatter_a"], 1.2)
        d = np.hypot(*(hits[["x_a", "y_a"]].to_numpy()[:, None]-self.flash).transpose(2, 0, 1)).min(0)
        self.assertGreaterEqual((d < 3).sum(), len(self.flash)-2)

    def test_large_and_small_galaxies(self):
        points = np.array([[0., 0.], [500., 0.], [5000., 0.]])
        galaxies = np.array([[0., 5., 3.], [900., 0., 600.], [510., 40., 5.], [505., -40., 5.], [490., 40., 5.], [495., 45., 5.]])
        self.assertEqual(C.masked(points, np.array([[1e5, 1e5]]), np.array([15.]), galaxies).tolist(), [True, True, False])

    def test_a_knock_on_the_mount_is_recognised(self):
        """Second images of all bright stars, displaced alike on both plates, pass the two lenses but not the check."""
        rng = np.random.default_rng(8)
        k = self.g < 11
        second = self.stars[k]+[70, -45]
        plates = [plate(rng, self.stars, self.g, second, self.g[k]+2, 400) for _ in range(2)]
        row, hits, _ = run(*plates, self.gaia)
        self.assertGreater(row["coincidences"], 50)
        self.assertGreater(hits.bumped.dropna().median(), .5)
        _, real, _ = run(self.a, self.b, self.gaia)
        self.assertLess(real.bumped.dropna().max(), .3)

    def test_efficiency_by_magnitude(self):
        _, _, eff = run(self.a, self.b, self.gaia)
        e = eff[eff.stars > 30].set_index("g")
        rate = e.both/e.stars
        self.assertGreater(rate[rate.index < 14].min(), .8)
        self.assertLess(rate[rate.index > 15].max(), .1)


class Brightness(unittest.TestCase):
    def test_specks_do_not_set_the_scale(self):
        """80,000 faint specks, a tenth of them on a star by accident, must not be called bright. Plate 176 did this."""
        rng = np.random.default_rng(5)
        g = np.minimum(16, 16-rng.exponential(1.5, 6000))
        star = -.4*(g-14)+rng.normal(0, .05, len(g))+4
        speck = rng.normal(2.6, .15, 80000)
        size = np.append(star, speck)
        chance = len(g)+rng.choice(80000, 8000, replace=False)
        i = np.append(np.arange(len(g)), chance)
        mag = C.magnitudes(size, i, np.append(g, rng.uniform(9, 17, len(chance))))
        self.assertGreater(np.quantile(mag[len(g):], .01), 14.5)
        bright = g < 14
        self.assertLess(np.abs(np.median(mag[:len(g)][bright]-g[bright])), .1)
        self.assertLess(np.quantile(np.abs(mag[:len(g)][bright]-g[bright]), .9), .5)


class RealPlates(unittest.TestCase):
    def test_speckled_plate_gets_a_brighter_limit(self):
        """Plate 176 has thousands of specks. The limit moves up until chance is negligible, and stays at 14 on clean pairs."""
        rows = {p.pair: C.run(p.pair, m, half)[0] for p, half, m in C.load("tuning") if p.pair in ("170-171", "176-177")}
        if len(rows) < 2:
            self.skipTest("not downloaded")
        self.assertEqual(rows["170-171"]["limit"], 14)
        self.assertLess(rows["176-177"]["limit"], 14)
        self.assertLessEqual(max(r["chance"] for r in rows.values()), C.QUIET)

    def test_two_asteroids_of_1914(self):
        """Plates 170 and 171 hold (133) Cyrene and (17) Thetis, at the places JPL gives, and no third bright point."""
        try:
            p, half, measured = next(x for x in C.load("tuning") if x[0].pair == "170-171")
        except StopIteration:
            self.skipTest("plates 170 and 171 are not downloaded")
        row, hits, eff = C.run(p.pair, measured, half)
        bright = hits[hits.counted]
        s = pd.read_csv(C.HERE/"data"/"solutions.csv").query("solution_num == 1").groupby("plate_id").first()
        s = min((s.loc[170], s.loc[171]), key=lambda v: v.fov1)
        jpl = C.tangent([147.684337, 153.108986], [10.157444, 16.558333], s.ra_icrs, s.dec_icrs)
        gap = np.hypot(*(bright[["x_a", "y_a"]].to_numpy()[:, None]-jpl).transpose(2, 0, 1))
        self.assertEqual(len(bright), 2)
        self.assertLess(gap.min(0).max(), 6)
        self.assertLess(row["single_a"]+row["single_b"], 600)
        e = eff[(eff.g > 11) & (eff.g < 13)]
        self.assertGreater(e.both.sum()/e.stars.sum(), .5)


class Vetting(unittest.TestCase):
    WHEN = pd.Timestamp("1914-03-24 00:34:07")

    def answer(self, status, text):
        with mock.patch.object(vet, "skybot", return_value=(status, text)), mock.patch.object(vet.time, "sleep"), \
                mock.patch.object(vet, "horizons", return_value=(153.10899, 16.55833)):
            return vet.asteroid(153.10998, 16.55813, self.WHEN)

    def test_failed_search_is_not_an_empty_one(self):
        """SkyBoT reported a broken connection like this on 22 December 2026, as an ordinary page."""
        broken = "# Flag: -1\n# Ticket: 1\nSkyBoT asteroid conesearch -> computeEphemeris: Connection closed"
        self.assertEqual(self.answer(200, broken), "no answer")
        self.assertEqual(self.answer(0, ""), "no answer")
        self.assertEqual(self.answer(200, ""), "no answer")
        self.assertEqual(self.answer(204, ""), "none")

    def test_other_nights_search_leaves_out_locked_plates(self):
        """The search goes through the whole archive, so it must name every test plate as excluded until the plan is posted."""
        asked = []

        def fake(adql):
            asked.append(adql)
            return pd.DataFrame({"plate_id": [], "ra_icrs": [], "dec_icrs": []})
        test = pd.read_csv(sample.HERE/"pairs-test.csv")
        with mock.patch.object(vet.archive, "query", fake), mock.patch.object(vet.archive, "check_lock", side_effect=SystemExit):
            vet.other_nights(155.6, 19.9, "1914-04-17")
        listed = set(map(int, asked[0].split("NOT IN (")[1].split(")")[0].split(",")))
        self.assertEqual(listed, {*test.plate_a, *test.plate_b})

    def test_other_nights_verdict(self):
        """A galaxy on 5 of 6 other nights counts, two stray specks do not, and the plate's own night is ignored."""
        def answer(places):
            t = pd.DataFrame([(p, 155.6+x/3600/np.cos(np.radians(19.9)), 19.9) for p, x in places], columns=["plate_id", "ra_icrs", "dec_icrs"])
            dates = pd.DataFrame({"plate_id": sorted(set(t.plate_id)), "date_orig_start": ["1914-04-17" if p == 1 else "1920-01-01" for p in sorted(set(t.plate_id))]})
            with mock.patch.object(vet.archive, "query", side_effect=[t, dates]):
                return vet.other_nights(155.6, 19.9, "1914-04-17")
        self.assertTrue(answer([(p, 1) for p in range(1, 7)]).startswith("ON OTHER NIGHTS (5 plates"))
        self.assertTrue(answer([(1, 0), (2, 3), (3, -4)]).startswith("not on other nights (2 plates"))

    def test_found_asteroid_gets_its_jpl_distance(self):
        row = " 17 | Thetis | 10 12 29.5767 | +16 33 21.625 | MB>Inner | 11.6 | 1.828 | 46.378 | -20.8 | 9.4 | 1.6 | 2.5"
        self.assertEqual(self.answer(200, "# Flag: 1\n# Ticket: 1\n"+row), "(17) Thetis V 11.6, 46\" by SkyBoT, 3\" by JPL")


class Sample(unittest.TestCase):
    def test_lists_are_the_frozen_ones(self):
        frozen = {"test": "ca20ee70a69b1daa200f0fcd01b96bf1eeb2156fcb6a0b71bfd86559b03b57e3",
                  "tuning": "cd6d51b9b9f3a232be75b2e25d89f80ce4d5a69436f06b5fbd2595218278373a"}
        for (name, code), t in zip(frozen.items(), reversed(sample.split(sample.candidates()[0]))):
            text = (sample.HERE/f"pairs-{name}.csv").read_bytes()
            self.assertEqual(hashlib.sha256(text).hexdigest(), code)
            self.assertEqual(t.to_csv(index=False, lineterminator="\n").encode(), text)

    def test_wrong_nights(self):
        for name in ("test", "tuning"):
            w = sample.wrong_nights(pd.read_csv(sample.HERE/f"pairs-{name}.csv"))
            self.assertTrue((w.night_a != w.night_b).all() and (w.lens_a != w.lens_b).all())
            self.assertEqual(w.to_csv(index=False, lineterminator="\n").encode(), (sample.HERE/f"wrong-nights-{name}.csv").read_bytes())
        self.assertEqual(hashlib.sha256((sample.HERE/"wrong-nights-test.csv").read_bytes()).hexdigest(), "b8353d16f75ac1662a05392194995b7c9d16bb2aa8d4b44480f0ad5dab17a225")

    def test_no_plate_or_night_in_both_lists(self):
        a, b = (pd.read_csv(sample.HERE/f"pairs-{n}.csv") for n in ("test", "tuning"))
        self.assertFalse(({*a.plate_a, *a.plate_b}) & ({*b.plate_a, *b.plate_b}))
        self.assertFalse(set(a.night) & set(b.night))
        self.assertTrue({170, 171} <= {*b.plate_a, *b.plate_b})

    def test_lock(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.object(fetch_sources, "HERE", Path(d)):
            fetch_sources.check_lock("tuning")
            self.assertRaises(SystemExit, fetch_sources.check_lock, "test")
            (Path(d)/"PLAN-POSTED.txt").write_text("https://example.org/plan")
            fetch_sources.check_lock("test")

    def test_star_circle_covers_the_field(self):
        """The corners of the square tangent field lie inside the circle that is asked for."""
        for ra, dec, half in ((0.4, 41, 6.), (150, 80, 6.), (10, -22, 2.3)):
            x, y = np.radians(np.array([[i, j] for i in (-half, half) for j in (-half, half)])).T
            r0, d0 = np.radians([ra, dec])
            k = np.cos(d0)-y*np.sin(d0)
            a, b = r0+np.arctan2(x, k), np.arctan2(np.sin(d0)+y*np.cos(d0), np.hypot(x, k))
            c = np.sin(d0)*np.sin(b)+np.cos(d0)*np.cos(b)*np.cos(r0-a)
            self.assertLess(np.degrees(np.arccos(c)).max(), half*fetch_gaia.REACH)


if __name__ == "__main__":
    unittest.main()
