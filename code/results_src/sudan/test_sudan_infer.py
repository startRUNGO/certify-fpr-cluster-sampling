# P5a Sudan: tests of the infer step that need no Sudan data and no GPU (SYNTHETIC crops; the device is forced to cpu through SUDAN_SMOKE for these tests only).
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ["SUDAN_THREADS"] = "1"      # explicit, same value in every test module (v2 change 3)
os.environ["SUDAN_SMOKE"] = "1"
os.environ["SUDAN_INFER_DEVICE"] = "cpu"
import sudan_caps  # noqa: E402,F401
import csv  # noqa: E402
import tempfile  # noqa: E402
import unittest  # noqa: E402
from pathlib import Path  # noqa: E402
try:
    import numpy as np  # noqa: E402
    import torch  # noqa: E402,F401
    from PIL import Image  # noqa: E402
    import sudan_infer as N  # noqa: E402
except (ImportError, AssertionError, FileNotFoundError) as e:     # needs torch, PIL and the frozen front-end files under the frozen root
    raise unittest.SkipTest(f"infer module could not be imported here: {e!r}")
import sudan_common as C  # noqa: E402


def make_crops(d, n=5, seed=0):
    d = Path(d)
    (d / "crops" / "GS").mkdir(parents=True)
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        arr = rng.integers(40, 220, (40 + 3 * i, 44, 3), dtype=np.uint8)
        p = d / "crops" / "GS" / f"r0000_{i:03d}.png"
        Image.fromarray(arr).save(p)
        rows.append(dict(file=f"GS/r0000_{i:03d}.png", subsite="GS", patient_id="g1", field_id="GS|g1|a", idx=i, label=0, x0=0, y0=0, x1=1, y1=1, r=1.0, png_sha256="0" * 64,
                         crop_sha256=C.sha256_file(p)))
    with open(d / "manifest.csv", "x", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return rows


class TestInferStatic(unittest.TestCase):
    def test_verbatim_blocks_equal_mh_infer(self):
        self.assertEqual(sorted(N.check_own_verbatim()), sorted(N.MH_BLOCKS))

    def test_changed_line_is_caught(self):
        ref = N.MH_INFER.read_text().splitlines()
        txt = Path(N.__file__).read_text()
        for old, new in (("Image.BILINEAR", "Image.NEAREST"), ("div_(255.0)", "div_(254.0)"), ("[0.485, 0.456, 0.406]", "[0.485, 0.456, 0.407]"), ("[[[0.58]], [[0.58]], [[0.58]]]", "[[[0.59]], [[0.58]], [[0.58]]]")):
            self.assertIn(old, txt)
            with self.assertRaises(AssertionError, msg=old):
                C.check_verbatim(txt.replace(old, new, 1), ref, "mh_infer", N.MH_BLOCKS)

    def test_pins_are_the_frozen_ones(self):
        self.assertEqual(C.sha256_file(N.MH_INFER), C.FROZEN["mh_infer"][1])
        self.assertEqual(C.sha256_file(N.PROD), C.FROZEN["prod"][1])
        self.assertEqual(C.sha256_file(N.MODEL_PY), C.FROZEN["malarianet"][1])
        self.assertEqual(N.IMG, 128)
        self.assertEqual(N.SEEDS, (41, 42, 43, 44, 45))


class TestInferData(unittest.TestCase):
    def setUp(self):
        self.d = Path(tempfile.mkdtemp()) / "construct_20261204T140000Z"
        self.d.mkdir()
        self.rows = make_crops(self.d)

    def test_manifest_checks(self):
        msha = C.sha256_file(self.d / "manifest.csv")
        rows = N.read_manifest(self.d, msha)
        self.assertEqual(len(rows), 5)
        with self.assertRaises(AssertionError):
            N.read_manifest(self.d, "0" * 64)

    def test_cache_matches_load_one_and_is_contiguous_nchw(self):
        rows = N.read_manifest(self.d, C.sha256_file(self.d / "manifest.csv"))
        t = N.load_cache(self.d, rows, 1)
        self.assertEqual(tuple(t.shape), (5, 3, 128, 128))
        self.assertTrue(t.is_contiguous())
        ref = np.stack([N.load_one((str(self.d / "crops" / r["file"]), True)) for r in rows])      # the archived order of operations
        self.assertTrue(np.array_equal(t.numpy(), np.ascontiguousarray(ref.transpose(0, 3, 1, 2))))

    def test_a_changed_crop_is_refused_before_decoding(self):
        rows = N.read_manifest(self.d, C.sha256_file(self.d / "manifest.csv"))
        Image.fromarray(np.zeros((30, 30, 3), np.uint8)).save(self.d / "crops" / "GS" / "r0000_002.png")      # same name, other bytes
        with self.assertRaises(AssertionError):
            N.load_cache(self.d, rows, 1)

    def test_nonzero_label_is_refused(self):
        d2 = Path(tempfile.mkdtemp()) / "c"
        d2.mkdir()
        rows = make_crops(d2)
        (d2 / "manifest.csv").unlink()
        rows[0]["label"] = 1
        with open(d2 / "manifest.csv", "x", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        with self.assertRaises(AssertionError):
            N.read_manifest(d2, C.sha256_file(d2 / "manifest.csv"))

    def test_main_refuses_without_ledger_before_reading_crops(self):
        out = self.d.parent / "sudan_infer_20261204T140001Z"
        ck = C.ckpt_dir()
        if not all((ck / f"a2_s{s}.pth").is_file() for s in C.SEEDS):
            self.skipTest(f"checkpoints not present in {ck} (set SUDAN_CKPT_DIR)")
        with self.assertRaises(C.LedgerError):
            N.main(["--crops_dir", str(self.d), "--manifest_sha", C.sha256_file(self.d / "manifest.csv"), "--out", str(out), "--sud", str(self.d.parent), "--ckpt_dir", str(ck)])
        self.assertFalse(out.exists())

    def test_cpu_forward_shape_if_checkpoint_present(self):
        ck = C.ckpt_dir()
        if not (ck / "a2_s41.pth").is_file():
            self.skipTest(f"checkpoint not present in {ck} (set SUDAN_CKPT_DIR)")
        rows = N.read_manifest(self.d, C.sha256_file(self.d / "manifest.csv"))
        t = N.load_cache(self.d, rows, 1)
        model = N.load_model(41, ck)
        lg = N.infer(model, t)
        self.assertEqual(lg.shape, (5, 2))
        self.assertTrue(np.isfinite(lg).all())
        self.assertTrue(np.array_equal(lg, N.infer(model, t)))      # same input, same process: identical


if __name__ == "__main__":
    unittest.main()
