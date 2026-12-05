# P5a Sudan smoke 2-4 (SPEC v2 section 6): the construct step on SYNTHETIC images.  No Sudan file is read, no classifier is loaded.
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ["SUDAN_THREADS"] = "1"      # explicit, same value in every test module (v2 change 3)
import sudan_caps  # noqa: E402,F401
import tempfile  # noqa: E402
import unittest  # noqa: E402
from pathlib import Path  # noqa: E402
try:
    import numpy as np  # noqa: E402
    import cv2  # noqa: E402
    import sudan_construct as K  # noqa: E402
except ImportError as e:      # run these tests in the environment that has numpy + opencv (the VM env or the Mac deeplearning env)
    raise unittest.SkipTest(f"numpy / cv2 missing: {e}")
import sudan_common as C  # noqa: E402

ROOT = C.P5_ROOT


def synth_field(r_cell=60, size=1700, spacing=180, R_field=780):
    """Circular bright field on a black background with dark disks of known radius; returns (BGR image, number of cells)."""
    img = np.zeros((size, size, 3), np.uint8)
    c = size // 2
    cv2.circle(img, (c, c), R_field, (205, 195, 215), -1)
    n = 0
    for x in range(c - 700, c + 701, spacing):
        for y in range(c - 700, c + 701, spacing):
            if ((x - c) ** 2 + (y - c) ** 2) ** 0.5 <= R_field - 2.6 * r_cell:
                cv2.circle(img, (x, y), r_cell, (120, 60, 150), -1)
                n += 1
    return cv2.GaussianBlur(img, (0, 0), 1.5), n


class TestVerbatim(unittest.TestCase):
    def test_own_blocks_equal_vendor(self):
        self.assertTrue(C.frozen_path(ROOT, "e7_crop_v2").is_file(), f"vendor e7_crop_v2.py not under {ROOT} (set SUDAN_FROZEN_ROOT): this test does not skip")
        found = K.check_own_verbatim(ROOT)
        self.assertEqual(sorted(found), sorted(K.E7_BLOCKS))

    def test_changed_line_is_caught(self):
        self.assertTrue(C.frozen_path(ROOT, "e7_crop_v2").is_file(), f"vendor e7_crop_v2.py not under {ROOT} (set SUDAN_FROZEN_ROOT): this test does not skip")
        ref = C.frozen_path(ROOT, "e7_crop_v2").read_text().splitlines()
        txt = Path(K.__file__).read_text()
        for old, new in (("param2=15", "param2=16"), ("(gray > 40)", "(gray > 41)"), ("dt[iy, ix] < 2*c[2]", "dt[iy, ix] < 3*c[2]"), ("PAD = 5\n# <<<", "PAD = 6\n# <<<")):
            self.assertIn(old, txt)
            with self.assertRaises(AssertionError, msg=old):
                C.check_verbatim(txt.replace(old, new, 1), ref, "e7", K.E7_BLOCKS)

    def test_grid(self):
        self.assertEqual(len(K.R0_GRID), 23)
        self.assertEqual((K.R0_GRID[0], K.R0_GRID[-1]), (30, 140))


class TestCalibRule(unittest.TestCase):
    """Erratum E2 part 2: r0 = middle of the plateau of all r0 with the minimal |median(D_i/GT_i) - 1|; the median detected radius only feeds the window sanity check."""
    def test_plateau_is_all_minimisers_sorted(self):
        D = {r0: ([100] if 50 <= r0 <= 65 else [10]) for r0 in K.R0_GRID}
        plateau, stat = K.plateau_r0(D, [100])
        self.assertEqual(plateau, [50, 55, 60, 65])
        self.assertEqual(K.plateau_mid(plateau), 55)             # even count: the smaller middle
        self.assertEqual(stat[30], 0.9)

    def test_plateau_mid_odd_and_full(self):
        self.assertEqual(K.plateau_mid([50, 55, 60, 65, 70]), 60)
        D = {r0: [100, 100] for r0 in K.R0_GRID}
        plateau, _ = K.plateau_r0(D, [100, 100])
        self.assertEqual(plateau, list(K.R0_GRID))
        self.assertEqual(K.plateau_mid(plateau), 85)

    def test_zero_detections_give_ratio_zero(self):
        self.assertEqual(K.ratio_stat(0, 50), 0.0)
        with self.assertRaises(AssertionError):
            K.ratio_stat(3, 0)

    def test_median_not_mean(self):
        D = {r0: [100, 100, 1000] for r0 in K.R0_GRID}
        self.assertTrue(all(v == 0.0 for v in K.plateau_r0(D, [100, 100, 100])[1].values()))

    def test_window_check_inside(self):
        info = K.check_radius_window(70, [49.0, 50.0, 51.0, 41.5])
        self.assertEqual(info["window"], [42.0, 98.0])
        self.assertEqual(info["median_radius"], 49.5)
        self.assertAlmostEqual(info["share_within_1px_of_lower_boundary"], 0.25)        # 41.5 <= 42 + 1
        self.assertEqual(info["n_detections"], 4)

    def test_window_check_boundaries_are_inclusive(self):
        lo, hi = K.radius_window(70)
        K.check_radius_window(70, [lo])
        K.check_radius_window(70, [hi])
        with self.assertRaises(K.R0Stop):
            K.check_radius_window(70, [lo - 0.01])
        with self.assertRaises(K.R0Stop):
            K.check_radius_window(70, [hi + 0.01])

    def test_window_check_stops_without_detections(self):
        with self.assertRaises(K.R0Stop):
            K.check_radius_window(70, [])
        self.assertTrue(issubclass(K.R0Stop, AssertionError))

    def test_select_r0_is_the_plateau_midpoint_and_the_radius_never_moves_it(self):
        D = {r0: ([100] if r0 == 70 else [10]) for r0 in K.R0_GRID}                 # the real-data shape: plateau [70]
        seen = []
        res = K.select_r0(D, [100], lambda r0: (seen.append(r0), [49.35] * 5)[1])
        self.assertEqual((res["r0"], res["plateau"], seen), (70, [70], [70]))
        D2 = {r0: ([100] if 40 <= r0 <= 100 else [10]) for r0 in K.R0_GRID}        # wide plateau 40..100 (13 points) -> middle = 70
        res2 = K.select_r0(D2, [100], lambda r0: [60.0] * 5)
        self.assertEqual(res2["r0"], 70)

    def test_select_r0_stops_when_the_median_radius_is_outside_the_window(self):
        D = {r0: ([100] if r0 == 70 else [10]) for r0 in K.R0_GRID}
        with self.assertRaises(K.R0Stop):
            K.select_r0(D, [100], lambda r0: [30.0] * 5)                            # window [42, 98]
        with self.assertRaises(K.R0Stop):
            K.select_r0(D, [100], lambda r0: [120.0] * 5)

    def test_refine_step_is_gone(self):
        self.assertFalse(hasattr(K, "refine_r0"))


class TestCalibSynthetic(unittest.TestCase):
    """SPEC smoke 3 (v3e3): on a circular-field image of known cell radius, r0 is the middle of the count plateau (no radius step) and the window check passes.
    The detected radius is described and checked against [0.6 r0, 1.4 r0]; it does not choose r0 (the crop scale does not depend on r0: e7 saves each detection with its own radius)."""
    @classmethod
    def setUpClass(cls):
        cls.r_true = 60
        cls.img, cls.gt = synth_field(cls.r_true)
        cls.D = {r0: [len(K.detect(cls.img, r0)[0])] for r0 in K.R0_GRID}
        cls.res = K.select_r0(cls.D, [cls.gt], lambda r0: [r for _cx, _cy, r in K.detect(cls.img, r0)[0]])

    def test_r0_is_the_plateau_midpoint(self):
        res = self.res
        self.assertEqual(res["r0"], K.plateau_mid(res["plateau"]))
        self.assertIn(res["r0"], res["plateau"])
        self.assertEqual(res["plateau"], sorted(res["plateau"]))

    def test_detector_returns_radii_in_original_pixels_inside_the_window(self):
        kept, _ = K.detect(self.img, self.res["r0"])
        self.assertTrue(all(len(k) == 3 for k in kept))
        lo, hi = K.radius_window(self.res["r0"])
        self.assertTrue(lo <= self.res["median_radius"] <= hi)
        self.assertTrue(all(lo - 1e-6 <= k[2] <= hi + 1e-6 for k in kept), "every kept radius lies in the e7 acceptance window")
        self.assertTrue(40 < self.res["median_radius"] < 80)                         # the synthetic cells have radius 60

    def test_detector_finds_the_cells_at_the_true_scale(self):
        D60 = len(K.detect(self.img, 60)[0])
        self.assertGreaterEqual(D60, 0.8 * self.gt)
        self.assertLessEqual(D60, 1.2 * self.gt)

    def test_stop_when_the_window_check_fails(self):
        with self.assertRaises(K.R0Stop):
            K.select_r0(self.D, [self.gt], lambda r0: [0.3 * r0] * 10)               # below 0.6 r0
        with self.assertRaises(K.R0Stop):
            K.check_radius_window(self.res["r0"], [r * 3 for _cx, _cy, r in K.detect(self.img, self.res["r0"])[0]])

    def test_kept_detections_are_circles_inside_the_field(self):
        kept, n_raw = K.detect(self.img, 60)
        self.assertGreaterEqual(n_raw, len(kept))
        for cx, cy, r in kept:
            self.assertLess(((cx - 850) ** 2 + (cy - 850) ** 2) ** 0.5, 780)
            self.assertTrue(30 < r < 100)


class TestRatioAndGates(unittest.TestCase):
    def test_ratio_keep_boundaries(self):
        self.assertTrue(K.ratio_keep(50, 100))        # 0.50 inclusive
        self.assertFalse(K.ratio_keep(49, 100))
        self.assertTrue(K.ratio_keep(150, 100))       # 1.50 inclusive
        self.assertFalse(K.ratio_keep(151, 100))
        self.assertFalse(K.ratio_keep(0, 100))

    def _gate(self, ratios_x100, visual=True, n_excluded=0):
        Ds = list(ratios_x100) + [10] * n_excluded         # ratio 0.10: excluded
        gts = [100] * len(ratios_x100) + [100] * n_excluded
        return K.subsite_gate(Ds, gts, visual)

    def test_exclusion_share_boundary_10_percent(self):
        ok = K.subsite_gate([100] * 18 + [10] * 2, [100] * 20, True)       # exactly 10 % excluded
        self.assertTrue(ok["ok_excluded"] and ok["constructed"])
        bad = K.subsite_gate([100] * 17 + [10] * 3, [100] * 20, True)      # 15 %
        self.assertFalse(bad["ok_excluded"] or bad["constructed"])

    def test_median_ratio_boundaries(self):
        self.assertTrue(self._gate([70, 70, 70])["constructed"])           # 0.70 inclusive
        self.assertFalse(self._gate([69, 69, 69])["constructed"])
        self.assertTrue(self._gate([115, 115, 115])["constructed"])        # 1.15 inclusive
        self.assertFalse(self._gate([116, 116, 116])["constructed"])

    def test_median_uses_kept_images_only(self):
        g = K.subsite_gate([100, 100, 100, 100, 100, 100, 100, 100, 100, 5], [100] * 10, True)    # one excluded (10 %), median of the 9 kept = 1.0
        self.assertEqual(g["median_ratio_kept"], 1.0)
        self.assertTrue(g["constructed"])

    def test_visual_check_is_required(self):
        self.assertFalse(self._gate([100, 100, 100], visual=False)["constructed"])

    def test_decision_stops_when_both_fail(self):
        good = self._gate([100, 100, 100])
        bad = self._gate([100, 100, 100], visual=False)
        self.assertEqual(K.construction_decision({"GS": good, "SOR": bad}), ["GS"])
        self.assertEqual(K.construction_decision({"GS": bad, "SOR": bad}), [])
        self.assertEqual(K.construction_decision({"GS": good, "SOR": good}), ["GS", "SOR"])


class TestMontageAndRefusals(unittest.TestCase):
    def test_tile_shows_a_green_circle_and_no_text(self):
        img, _ = synth_field()
        t = K.draw_tile(img, 850, 850, 60)
        self.assertEqual(t.shape, (200, 200, 3))
        green = (t[:, :, 1] == 255) & (t[:, :, 0] == 0) & (t[:, :, 2] == 0)
        self.assertGreater(int(green.sum()), 100)

    def test_tile_at_the_border_does_not_crash(self):
        img, _ = synth_field()
        t = K.draw_tile(img, 5, 5, 60)
        self.assertEqual(t.shape, (200, 200, 3))

    def test_main_refuses_without_open_ledger_before_reading_the_index(self):
        self.assertTrue(C.frozen_path(ROOT, "e7_crop_v2").is_file(), f"vendor e7_crop_v2.py not under {ROOT} (set SUDAN_FROZEN_ROOT): this test does not skip")
        d = Path(tempfile.mkdtemp())
        out = d / "construct_20261204T130000Z"
        with self.assertRaises(C.LedgerError):
            K.main(["--stage", "calib", "--sud", str(d), "--index_dir", str(d / "no_such_index"), "--index_sha", "0" * 64, "--out", str(out), "--root", str(ROOT)])
        self.assertFalse(out.exists())

    def test_full_stage_needs_calib_arguments(self):
        d = Path(tempfile.mkdtemp())
        with self.assertRaises(AssertionError):
            K.main(["--stage", "full", "--sud", str(d), "--index_dir", str(d), "--index_sha", "0" * 64, "--out", str(d / "construct_20261204T130001Z")])


if __name__ == "__main__":
    unittest.main()
