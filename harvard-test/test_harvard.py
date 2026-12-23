"""Checks on made-up plates. python -m pytest test_harvard.py"""
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits
from astropy.wcs import WCS

import detect as D
import fetch
import heights as H
import match as M
from fetch import HERE

PIXEL = 32.


def wcs(n=1000, ra=100., dec=20., pixel=PIXEL):
    h = fits.Header({"CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN", "CRVAL1": ra, "CRVAL2": dec, "CRPIX1": n/2, "CRPIX2": n/2, "CD1_1": -pixel/3600, "CD2_2": pixel/3600})
    return WCS(h)


def fake(x, y, mag, sx=(), sy=(), sg=(), n=1000):
    """A plate with spots at x, y and stars at sx, sy."""
    w = wcs(n)
    v = M.unit(*w.all_pix2world(np.array(x, float), np.array(y, float), 1))
    k = M.unit(*w.all_pix2world(np.array(sx, float), np.array(sy, float), 1)) if len(sx) else np.zeros((0, 3))
    return {"v": v, "mag": np.array(mag, float), "width": np.ones(len(v)), "known": k, "g": np.array(sg, float), "wcs": w, "shape": (n, n), "centre": M.unit(100., 20.)}


def test_a_flash_is_on_both_plates_and_a_flaw_on_one():
    a = fake([200, 500, 700], [300, 500, 100], [11, 11, 12])
    b = fake([200.5, 520, 100], [300.4, 500, 700], [11.4, 11, 12])
    i, j = M.both(a, b, np.arange(3), np.arange(3), M.R_PAIR*PIXEL)
    assert i.tolist() == [0] and j.tolist() == [0]


def test_points_of_unlike_brightness_are_not_one_flash():
    a, b = fake([200], [300], [9]), fake([200], [300], [12])
    assert len(M.both(a, b, np.arange(1), np.arange(1), M.R_PAIR*PIXEL)[0]) == 0


def test_only_light_beyond_the_known_stars_counts():
    a = fake([100, 300, 500, 700], [100, 300, 500, 700], [11, 9.4, 11.25, 11], sx=[100, 300, 500, 501, 701], sy=[100, 300, 500, 500, 700], sg=[11, 11, 12, 12, 2.5])
    assert M.unknown(a, PIXEL).tolist() == [False, True, False, False]


def test_handwriting_is_left_out():
    p = {"px": np.array([100., 104, 108, 400, 700, 705, 300, 303, 306]), "py": np.array([1330., 1332, 1328, 400, 700, 700, 300, 300, 300]),
         "mag": np.array([9., 9, 9, 9, 9, 9, 10, 13.5, 13.5])}
    assert M.alone(np.arange(9), p).tolist() == [3, 4, 5, 6, 7, 8]        # a bright spot among faint specks stays


def test_a_shift_moves_points_by_the_stated_angle():
    v = M.unit(np.array([10., 200.]), np.array([5., -60.]))
    moved = M.tilt(v, np.radians(.3), np.radians(-.4))
    assert np.degrees(2*np.arcsin(np.linalg.norm(moved-v, axis=1)/2)) == pytest.approx([.5, .5], abs=1e-3)
    ra, dec = M.radec(moved)
    assert dec-np.array([5., -60.]) == pytest.approx([-.4, -.4], abs=.01)


def test_shifted_plates_lose_the_flash():
    a, b = fake([200], [300], [11]), fake([200], [300], [11])
    for s in M.OFFSETS:
        assert len(M.both(a, b, np.arange(1), np.arange(1), M.R_PAIR*PIXEL, np.radians(np.array(s)*PIXEL/3600))[0]) == 0


def test_the_edge_of_a_plate_is_not_used():
    a = fake([], [], [])
    v = M.unit(*a["wcs"].all_pix2world(np.array([500., 10., 990., 500.]), np.array([500., 500., 500., 5.]), 1))
    assert M.on(a, v).tolist() == [True, False, False, False]
    assert not M.on(a, -v).any()


def test_spots_are_found_where_they_are():
    rng = np.random.default_rng(3)
    d = rng.normal(3800, 30, (600, 700)).astype("f4")
    y, x = np.mgrid[:600, :700]
    for cx, cy in ((200.3, 310.), (450., 99.6)):
        d += 900*np.exp(-((x-cx)**2+(y-cy)**2)/2/.8**2)
    s = D.spots(d)
    s = s[s[:, 2] > 12]
    assert len(s) == 2
    assert np.sort(s[:, 0]) == pytest.approx([201.3, 451.], abs=.15) and np.sort(s[:, 1]) == pytest.approx([100.6, 311.], abs=.15)


def test_no_plate_or_night_is_in_both_lists():
    a, b = (pd.read_csv(HERE/f"pairs-{k}.csv") for k in ("tuning", "test"))
    assert not {*a.plate_a, *a.plate_b} & {*b.plate_a, *b.plate_b}
    assert not {*a.night} & {*b.night}


def test_test_plates_are_locked_until_the_plan_is_posted():
    if (HERE/"PLAN-POSTED.txt").exists():
        pytest.skip("the plan is posted")
    with pytest.raises(SystemExit):
        fetch.check_lock("test")
    for script in ("fetch.py", "match.py"):
        r = subprocess.run([sys.executable, HERE/script, "test"], capture_output=True, text=True, cwd=HERE)
        assert r.returncode and "Locked" in r.stderr


def two_views(distance, mjd=28000.1):
    """A light above the shared field, as Cambridge and Oak Ridge see it, with 40 unrelated spots on each plate."""
    v = M.unit(100.1, 20.1)[None]
    here, there = H.place("Cambridge", mjd), H.place("Oak Ridge", mjd)
    u = H.seen_from(v, here, there, distance)
    rng = np.random.default_rng(7)
    a, b = (fake(rng.uniform(30, 970, 40), rng.uniform(30, 970, 40), rng.uniform(10, 12, 40)) for _ in "ab")
    a["v"], b["v"] = np.concatenate([a["v"], v]), np.concatenate([b["v"], u])
    a["mag"], b["mag"] = np.append(a["mag"], 11), np.append(b["mag"], 11.2)
    return a, b, np.degrees(np.arccos(np.clip(v@u.T, -1, 1)))[0, 0]*3600


def test_the_two_stations_are_38_km_apart():
    assert np.linalg.norm(H.place("Cambridge", 28000.)-H.place("Oak Ridge", 28000.)) == pytest.approx(38, abs=1)


@pytest.mark.parametrize("distance", [8000, 36000])
def test_the_distance_of_a_shifted_flash_is_measured(distance):
    a, b, shift = two_views(distance)
    assert shift > 60
    all_of = np.arange(41)
    found = [f for f in H.search(a, b, all_of, all_of, "Cambridge", "Oak Ridge", 28000.09, 30, PIXEL) if f[:2] == (40, 40)]
    assert len(found) == 1 and found[0][2] == pytest.approx(distance, rel=.35)
    assert not [f for f in H.search(a, b, all_of, all_of, "Cambridge", "Oak Ridge", 28000.09, 30, PIXEL, turn=180) if f[:2] == (40, 40)]


def test_turning_the_line_of_shifts_keeps_its_length():
    h, c = np.array([20., -30., 5.]), M.unit(100., 20.)
    t = H.turned(h, c, 180)
    assert np.linalg.norm(t) == pytest.approx(np.linalg.norm(h)) and t@c == pytest.approx(h@c)
    assert t-c*(t@c) == pytest.approx(-(h-c*(h@c)))


def test_a_far_light_is_not_shifted():
    a, b, shift = two_views(4e8)
    all_of = np.arange(41)
    found = [f for f in H.search(a, b, all_of, all_of, "Cambridge", "Oak Ridge", 28000.09, 30, PIXEL) if f[:2] == (40, 40)]
    assert shift < 1 and len(found) == 1 and found[0][2] == np.inf


def test_a_turned_scan_keeps_its_places(monkeypatch):
    """A star at a known full-resolution pixel must be at the same place of the sky on the small scan, however the plate was turned."""
    import base64
    import gzip
    full = fits.Header({"CRVAL1": 80., "CRVAL2": 20., "CRPIX1": 90., "CRPIX2": 110., "CD1_1": -.001, "CD1_2": 0., "CD2_1": 0., "CD2_2": .001,
                        "PV1_0": 0., "PV1_1": 1., "PV1_2": 0., "PV2_0": 0., "PV2_1": 1., "PV2_2": 0.})
    for degrees, k in ((0, 0), (180, 2), (90, -1), (270, 1)):
        scan = np.zeros((16*20+9, 16*15+11))
        scan[16*7:16*8, 16*4:16*5] = 1.                                     # one small pixel is bright
        turned = np.rot90(scan, k)
        y, x = np.argwhere(turned).mean(0)
        r = {"mosaic": {"b01Height": turned.shape[0], "b01Width": turned.shape[1], "legacyRotation": degrees},
             "astrometry": {"rotationDelta": 0, "b01HeaderGz": base64.b64encode(gzip.compress(full.tostring(sep="\n").encode())).decode()}}
        monkeypatch.setattr(D, "record", lambda plate: r)
        small = np.rot90(scan[:16*20, :16*15].reshape(20, 16, 15, 16).mean((1, 3)), k)
        sy, sx = np.argwhere(small == 1)[0]
        here = D.sky("x").all_pix2world(sx+1, sy+1, 1)
        w = fits.Header({"CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN"} | {key: full[key] for key in full if not key.startswith("PV")})
        assert [float(v) for v in here] == pytest.approx([float(v) for v in WCS(w).all_pix2world(x+1, y+1, 1)], abs=1e-6)


def test_cutouts_are_laid_over_the_stars():
    import sheet as X
    rng = np.random.default_rng(5)
    stars = rng.uniform(-250, 250, (9, 2))
    s = np.column_stack([np.full(9, 20.), stars-[-11., 59.]])
    shift, n = X.offset(s, stars)
    assert n >= 8 and shift == pytest.approx([-11, 59], abs=1)
    assert X.offset(np.zeros((0, 3)), stars)[1] == 0
