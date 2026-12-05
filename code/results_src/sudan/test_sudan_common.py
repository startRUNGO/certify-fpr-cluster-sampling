# P5a Sudan: tests of the shared helpers (pins, ledger, verbatim check, thread caps).  No Sudan file is read.
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ["SUDAN_THREADS"] = "1"      # explicit, same value in every test module (v2 change 3)
import sudan_caps  # noqa: E402,F401
import tempfile  # noqa: E402
import unittest  # noqa: E402
from pathlib import Path  # noqa: E402
import sudan_common as C  # noqa: E402


class TestCaps(unittest.TestCase):
    def test_thread_caps(self):
        for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            self.assertEqual(os.environ[k], str(sudan_caps.THREADS))
        self.assertEqual(sudan_caps.THREADS, int(os.environ.get("SUDAN_THREADS", "1")))


class TestPins(unittest.TestCase):
    def test_frozen_pins_equal_files_on_this_machine(self):
        root = C.P5_ROOT
        missing = [n for n in C.FROZEN if not C.frozen_path(root, n).is_file()]
        self.assertEqual(missing, [], f"frozen files not present under {root} (set SUDAN_FROZEN_ROOT): this test does not skip")
        got = C.assert_frozen_shas(root)       # raises on any mismatch (also validates the transcription of the pins)
        self.assertEqual(set(got), set(C.FROZEN))

    def test_ckpt_pins_equal_files(self):
        d = C.ckpt_dir()           # SUDAN_CKPT_DIR first, else <frozen root>/results_src/m5/vendor
        for sd, h in C.CKPT_SHAS.items():
            p = d / f"a2_s{sd}.pth"
            if not p.is_file():
                self.skipTest(f"checkpoint {p} not present (set SUDAN_CKPT_DIR)")
            self.assertEqual(C.sha256_file(p), h)

    def test_pin_shapes(self):
        for h in list(C.PIN_GT.values()) + [C.PIN_PNG_SUMS, C.SP_JSON_SHA] + list(C.CKPT_SHAS.values()) + [v[1] for v in C.FROZEN.values()]:
            self.assertRegex(h, r"^[0-9a-f]{64}$")
        self.assertEqual(sorted(C.PLATT_PINS), [41, 42, 43, 44, 45])
        self.assertEqual(C.PATIENT_SOURCE, "gt")


class TestLedger(unittest.TestCase):
    def _ledger(self, lines):
        d = tempfile.mkdtemp()
        p = Path(d) / "LEDGER_sudan.tsv"
        p.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return p

    def test_missing_ledger_refuses(self):
        with self.assertRaises(C.LedgerError):
            C.require_ledger_open(Path(tempfile.mkdtemp()) / "nope.tsv", "index")

    def test_open_after_start(self):
        p = self._ledger(["# header", "2026-12-04T12:00:00Z\tindex\t开始\tx"])
        self.assertTrue(C.require_ledger_open(p, "index"))
        p2 = self._ledger(["2026-12-04T12:00:00Z\tinfer\tstart\tx"])
        self.assertTrue(C.require_ledger_open(p2, "infer"))

    def test_done_closes_the_step(self):
        p = self._ledger(["t\tindex\t开始\tx", "t\tindex\t完成\ty"])
        with self.assertRaises(C.LedgerError):
            C.require_ledger_open(p, "index")

    def test_other_step_does_not_open(self):
        p = self._ledger(["t\tconstruct-calib\t开始\tx"])
        with self.assertRaises(C.LedgerError):
            C.require_ledger_open(p, "construct-full")

    def test_unknown_step(self):
        p = self._ledger(["t\tindex\t开始\tx"])
        with self.assertRaises(AssertionError):
            C.require_ledger_open(p, "bogus")


class TestVerbatim(unittest.TestCase):
    REF = ["a = 1", "def f(x):", "    return x + 1", "b = 2"]

    def test_ok_and_indentation_insensitive(self):
        txt = "# >>> verbatim t 2-3\n        def f(x):\n          return x + 1\n# <<<\n"
        self.assertEqual(C.check_verbatim(txt, self.REF, "t", [(2, 3)]), [(2, 3)])

    def test_changed_line_fails(self):
        txt = "# >>> verbatim t 2-3\ndef f(x):\n    return x + 2\n# <<<\n"
        with self.assertRaises(AssertionError):
            C.check_verbatim(txt, self.REF, "t", [(2, 3)])

    def test_missing_block_fails(self):
        txt = "# >>> verbatim t 1-1\na = 1\n# <<<\n"
        with self.assertRaises(AssertionError):
            C.check_verbatim(txt, self.REF, "t", [(1, 1), (2, 3)])


class TestWriters(unittest.TestCase):
    def test_x_mode_refuses_overwrite_and_nan(self):
        d = Path(tempfile.mkdtemp())
        C.write_x(d / "a.txt", "hi\n")
        with self.assertRaises(FileExistsError):
            C.write_x(d / "a.txt", "again")
        with self.assertRaises(ValueError):
            C.write_json_x(d / "n.json", {"v": float("nan")})
        C.write_sums(d)
        sums = C.read_sums(d)
        self.assertEqual(set(sums), {"a.txt"})
        with self.assertRaises(FileExistsError):
            C.write_sums(d)

    def test_out_name(self):
        d = Path(tempfile.mkdtemp())
        C.check_out_name(d / "index_20261204T101010Z", "index")
        with self.assertRaises(AssertionError):
            C.check_out_name(d / "index_latest", "index")
        (d / "index_20261204T101011Z").mkdir()
        with self.assertRaises(AssertionError):
            C.check_out_name(d / "index_20261204T101011Z", "index")


if __name__ == "__main__":
    unittest.main()
