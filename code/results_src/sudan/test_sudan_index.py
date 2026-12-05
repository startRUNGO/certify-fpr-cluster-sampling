# P5a Sudan smoke 1 (SPEC v2 section 6): the index step on SYNTHETIC trees.  The bad cases below must all be stopped.
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ["SUDAN_THREADS"] = "1"      # explicit, same value in every test module (v2 change 3)
import sudan_caps  # noqa: E402,F401
import shutil  # noqa: E402
import tempfile  # noqa: E402
import unittest  # noqa: E402
from pathlib import Path  # noqa: E402
import sudan_common as C  # noqa: E402
import sudan_index as I  # noqa: E402

EXPECT = I.Expect(n_png=6, n_thumbs=2, n_cells=60, sites={"GS": (2, 3), "SOR": (2, 3)})


def write_gt(path, rows, header, crlf=True, bom=True):
    path.parent.mkdir(parents=True, exist_ok=True)
    nl = "\r\n" if crlf else "\n"
    txt = nl.join([",".join(header)] + [",".join(str(x) for x in r) for r in rows]) + nl
    path.write_bytes((b"\xef\xbb\xbf" if bom else b"") + txt.encode("utf-8"))


def make_tree(root, *, thumbs=2, noise=False, unknown=None, extra_png=False, drop_gt_row=False, dup_name=False, patient_clash=False, folder_mismatch=False):
    """GS: patients g1 (2 images), g2 (1); SOR: s1 (2), s2 (1).  GS image ids carry no '.png', SOR ids do.  10 cells per image."""
    root = Path(root)
    gs = [("g1", "g1_a", 10, 0), ("g1", "g1_b", 10, 0), ("g2", "g2_a", 10, 0)]
    sor = [("s1", "s1_a.png", 10, 0), ("s1", "s1_b.png", 10, 0), ("s2", "s2_a.png", 10, 0)]
    if patient_clash:
        sor[2] = ("g2", "s2_a.png", 10, 0)       # patient id g2 also in GS
    if drop_gt_row:
        sor = sor[:2]
    write_gt(root / "stageA" / "GS" / "thin" / "GT" / "Negative Samples.csv", [(p, i, c, n) for p, i, c, n in gs], ["Patient_id", "image_id", "cell_count_gt", "infected_count_gt"])
    write_gt(root / "stageA" / "SOR" / "thin" / "GT" / "Negative Samples.csv", [(p, i, c, n) for p, i, c, n in sor], ["patient_id", "image_id", "cell_count_gt", "infected_count_gt"])
    for sub, rows, top in (("GS", gs, "stageB"), ("SOR", sor, "stageB2")):
        for p, i, c, n in rows:
            stem = i[:-4] if i.endswith(".png") else i
            folder = f"{p}_1" if not folder_mismatch else f"x{p}"
            d = root / top / sub / folder
            d.mkdir(parents=True, exist_ok=True)
            (d / f"{stem}.png").write_bytes(b"\x89PNG" + stem.encode())
    for k in range(thumbs):
        d = root / ("stageB" if k % 2 == 0 else "stageB2") / ("GS" if k % 2 == 0 else "SOR") / "g1_1"
        d.mkdir(parents=True, exist_ok=True)
        (d / f"Thumbs.db" if k < 2 else d / f"Thumbs{k}.db").write_bytes(b"t")
    (root / "stageB" / "NOT_USED_old").mkdir(parents=True, exist_ok=True)
    (root / "stageB" / "NOT_USED_old" / "z.png").write_bytes(b"ignored")
    if noise:      # the non-image files found in the real download folders (erratum E1)
        (root / "stageB" / "FETCH_LOG.tsv").write_text("log\n")
        (root / "stageB2" / "FETCH_LOG.tsv").write_text("log\n")
        (root / "stageB" / "SHA256SUMS").write_text("0" * 64 + "  x\n")
        (root / "stageB" / "GS" / "g1_1" / "NOT_USED_partial_g1_c.png").write_bytes(b"partial")
        (root / "stageB2" / "NOT_USED_dir").mkdir(exist_ok=True)
        (root / "stageB2" / "NOT_USED_dir" / "q.png").write_bytes(b"q")
    if unknown:
        (root / "stageB" / "GS" / "g1_1" / unknown).write_bytes(b"?")
    if extra_png:
        (root / "stageB" / "GS" / "g1_1" / "extra.png").write_bytes(b"x")
    if dup_name:
        d = root / "stageB2" / "GS" / "g1_1"
        d.mkdir(parents=True, exist_ok=True)
        (d / "g1_a.png").write_bytes(b"dup")
    return root


class TestIndex(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(lambda: None)    # temp dirs are left for the OS (never rm -rf in this project)
        self._re = C.PATIENT_RE

    def tearDown(self):
        C.PATIENT_RE = self._re

    def build(self, **kw):
        root = make_tree(self.tmp / ("t%d" % len(list(self.tmp.iterdir()))), **kw)
        return I.build_index(root, expect=EXPECT, pins=None)

    def test_good_tree(self):
        rows, rep = self.build()
        self.assertEqual(len(rows), 6)
        self.assertEqual([r["row"] for r in rows], list(range(6)))
        self.assertEqual([(r["subsite"], r["patient_id"], r["name"]) for r in rows], sorted((r["subsite"], r["patient_id"], r["name"]) for r in rows))
        self.assertEqual(rows[0]["field_id"], "GS|g1|g1_a")
        self.assertEqual(rows[3]["field_id"], "SOR|s1|s1_a")      # '.png' suffix of the SOR table is stripped
        self.assertEqual(rep["per_site"]["GS"]["patients"], 2)
        self.assertEqual(rep["n_thumbs_dropped"], 2)
        self.assertTrue(all(len(r["png_sha256"]) == 64 for r in rows))
        self.assertFalse(rep["pins_asserted"])

    def test_folder_names_are_not_parsed(self):
        rows, _ = self.build(folder_mismatch=True)       # folders no longer equal <patient>_<slide>; patient still comes from the GT table
        self.assertEqual({r["patient_id"] for r in rows if r["subsite"] == "GS"}, {"g1", "g2"})

    def test_E1_known_non_image_files_are_ignored_and_counted(self):
        rows, rep = self.build(noise=True)
        self.assertEqual(len(rows), 6)                                     # only the real PNGs
        self.assertTrue(all("NOT_USED_" not in r["png_relpath"] for r in rows))
        ig = rep["ignored_files_by_class"]
        self.assertEqual(ig["FETCH_LOG.tsv"], 2)
        self.assertEqual(ig["SHA256SUMS"], 1)
        self.assertEqual(ig["Thumbs.db"], 2)
        self.assertEqual(ig["NOT_USED_*"], 3)                              # partial png, png below stageB2/NOT_USED_dir, z.png below stageB/NOT_USED_old (always in make_tree)
        self.assertEqual(rep["n_png"], 6)

    def test_E1_unknown_file_stops(self):
        for name in ("notes.txt", "g1_x.jpg", "Thumbs.DB", "FETCH_LOG.tsv.bak", "readme"):
            with self.assertRaises(AssertionError, msg=name):
                self.build(noise=True, unknown=name)

    def test_E1_png_must_be_in_the_sums_file(self):
        root = make_tree(self.tmp / "e1s", noise=True)
        rows, _ = I.build_index(root, expect=EXPECT, pins=None)
        short = root / "SHA256SUMS_short.txt"
        short.write_text("".join(f"{r['png_sha256']}  {r['png_relpath']}\n" for r in rows[:-1]))
        with self.assertRaises(AssertionError):
            I.build_index(root, expect=EXPECT, pins=None, sums_path=short)
        full = root / "SHA256SUMS_full.txt"
        full.write_text("".join(f"{r['png_sha256']}  {r['png_relpath']}\n" for r in rows))
        self.assertEqual(I.build_index(root, expect=EXPECT, pins=None, sums_path=full)[1]["png_sums_lines_verified"], 6)

    def test_thumbs_count_must_be_exact(self):
        with self.assertRaises(AssertionError):
            self.build(thumbs=1)

    def test_extra_png_row_count_mismatch(self):
        with self.assertRaises(AssertionError):
            self.build(extra_png=True)

    def test_gt_row_without_image(self):
        with self.assertRaises(AssertionError):
            self.build(drop_gt_row=True)

    def test_duplicate_file_name(self):
        with self.assertRaises(AssertionError):
            self.build(dup_name=True)

    def test_patient_in_two_subsites(self):
        with self.assertRaises(AssertionError):
            self.build(patient_clash=True)

    def test_patient_sources_disagree(self):
        C.PATIENT_RE = r"stage\w*/\w+/([^/]+)/"           # takes the FOLDER name; folder_mismatch makes it differ from the GT table
        with self.assertRaises(AssertionError):
            I.build_index(make_tree(self.tmp / "mm", folder_mismatch=True), expect=EXPECT, pins=None)

    def test_patient_sources_agree_then_pass(self):
        C.PATIENT_RE = r"stage\w*/\w+/(\w+?)_1/"
        rows, _ = I.build_index(make_tree(self.tmp / "ok"), expect=EXPECT, pins=None)
        self.assertEqual(len(rows), 6)

    def test_cell_total_assertion(self):
        bad = I.Expect(n_png=6, n_thumbs=2, n_cells=61, sites=EXPECT.sites)
        with self.assertRaises(AssertionError):
            I.build_index(make_tree(self.tmp / "c"), expect=bad, pins=None)

    def test_infected_must_be_zero(self):
        root = make_tree(self.tmp / "inf")
        write_gt(root / "stageA" / "GS" / "thin" / "GT" / "Negative Samples.csv", [("g1", "g1_a", 10, 1), ("g1", "g1_b", 10, 0), ("g2", "g2_a", 10, 0)],
                 ["Patient_id", "image_id", "cell_count_gt", "infected_count_gt"])
        with self.assertRaises(AssertionError):
            I.build_index(root, expect=EXPECT, pins=None)

    def test_png_sums_check(self):
        root = make_tree(self.tmp / "sums")
        rows, _ = I.build_index(root, expect=EXPECT, pins=None)
        good = root / "SHA256SUMS_ok.txt"
        good.write_text("".join(f"{r['png_sha256']}  ./{r['png_relpath']}\n" for r in rows))
        rows2, rep = I.build_index(root, expect=EXPECT, pins=None, sums_path=good)
        self.assertEqual(rep["png_sums_lines_verified"], 6)
        bad = root / "SHA256SUMS_bad.txt"
        bad.write_text("".join(f"{'0' * 64 if i == 0 else r['png_sha256']}  {r['png_relpath']}\n" for i, r in enumerate(rows)))
        with self.assertRaises(AssertionError):
            I.build_index(root, expect=EXPECT, pins=None, sums_path=bad)

    def test_column_resolution_is_case_insensitive_and_ambiguity_fails(self):
        self.assertEqual(I.resolve_col(["Patient_id", "Image_ID"], I.IMG_COLS, None, "image"), "Image_ID")
        with self.assertRaises(AssertionError):
            I.resolve_col(["image_id", "image_name"], I.IMG_COLS, None, "image")
        with self.assertRaises(AssertionError):
            I.resolve_col(["a", "b"], I.IMG_COLS, None, "image")

    def test_write_and_ledger_gate(self):
        root = make_tree(self.tmp / "w")
        rows, rep = I.build_index(root, expect=EXPECT, pins=None)
        out = root / "index_20261204T120000Z"
        I.write_index(out, rows, rep)
        self.assertEqual(sorted(p.name for p in out.iterdir()), ["SHA256SUMS", "index.csv", "index_report.json"])
        with self.assertRaises(FileExistsError):
            I.write_index(out, rows, rep)
        # main() refuses before reading anything when the ledger has no open 'index' line
        with self.assertRaises(C.LedgerError):
            I.main(["--sud", str(root), "--out", str(root / "index_20261204T120001Z"), "--exclude_list", str(root / "ex.tsv"), "--exclude_sha", "0" * 64])
        self.assertFalse((root / "index_20261204T120001Z").exists())


EX_EXPECT = I.Expect(n_png=6, n_thumbs=2, n_cells=60, sites={"GS": (2, 3), "SOR": (2, 3)}, n_final=5, sites_final={"GS": (2, 3), "SOR": (2, 2)})


def write_ex(path, lines, header="png_relpath\treason"):
    Path(path).write_text("\n".join([header] + lines) + "\n", encoding="utf-8")
    return C.sha256_file(path)


class TestExclusionE2(unittest.TestCase):
    """Erratum E2: an undecodable source image is excluded together with its own GT row; 6 -> 5 here (406 -> 405 for real), patient counts unchanged."""
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.root = make_tree(self.tmp / "t")
        self.rel = "stageB2/SOR/s1_1/s1_b.png"

    def _ex(self, lines, **kw):
        p = self.tmp / "ex.tsv"
        if p.exists():
            p.unlink()
        sha = write_ex(p, lines, **kw)
        return I.load_exclude(p, sha)

    def test_exclusion_removes_the_image_and_its_gt_row(self):
        rows, rep = I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=self._ex([f"{self.rel}\tPIL: image file is truncated"]))
        self.assertEqual(len(rows), 5)
        self.assertNotIn("s1_b", " ".join(r["field_id"] for r in rows))
        self.assertEqual(rep["n_png_before_exclusion"], 6)
        self.assertEqual(rep["n_excluded"], 1)
        ex = rep["excluded_images"][0]
        self.assertEqual((ex["subsite"], ex["patient_id"], ex["patient_images_remaining"], ex["cell_count_gt"]), ("SOR", "s1", 1, 10))
        self.assertEqual(rep["gt_cells_total_before_exclusion"], 60)
        self.assertEqual(rep["gt_cells_total_after_exclusion"], 50)
        self.assertEqual(rep["per_site"]["SOR"], dict(patients=2, images=2, cells_gt=20))
        self.assertEqual([r["row"] for r in rows], list(range(5)))

    def test_suffix_path_without_the_stage_folder_is_accepted(self):
        rows, rep = I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=self._ex(["SOR/s1_1/s1_b.png\tcorrupt"]))
        self.assertEqual(rep["excluded_images"][0]["png_relpath"], self.rel)

    def test_png_sums_still_cover_all_images_including_the_excluded_one(self):
        rows0, _ = I.build_index(self.root, expect=EXPECT, pins=None)
        sums = self.root / "SHA256SUMS_all.txt"
        sums.write_text("".join(f"{r['png_sha256']}  {r['png_relpath']}\n" for r in rows0))
        _, rep = I.build_index(self.root, expect=EX_EXPECT, pins=None, sums_path=sums, exclude=self._ex([f"{self.rel}\tx"]))
        self.assertEqual(rep["png_sums_lines_verified"], 6)

    def test_unknown_entry_stops(self):
        with self.assertRaises(AssertionError):
            I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=self._ex(["stageB2/SOR/s1_1/nope.png	x"]))

    def test_wrong_final_count_stops(self):
        with self.assertRaises(AssertionError):                                 # nothing excluded but 5 expected
            I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=None)
        with self.assertRaises(AssertionError):                                 # two excluded but 5 expected
            I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=self._ex([f"{self.rel}\tx", "stageB/GS/g1_1/g1_a.png\tx"]))

    def test_removing_a_whole_patient_stops(self):
        with self.assertRaises(AssertionError):                                 # s2 has one image only: patient count would change
            I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=self._ex(["stageB2/SOR/s2_1/s2_a.png\tx"]))

    def test_list_sha_header_reason_duplicates(self):
        p = self.tmp / "ex2.tsv"
        sha = write_ex(p, [f"{self.rel}\tx"])
        with self.assertRaises(AssertionError):
            I.load_exclude(p, "0" * 64)
        with self.assertRaises(AssertionError):
            I.load_exclude(p, "")
        p3 = self.tmp / "ex3.tsv"
        with self.assertRaises(AssertionError):
            I.load_exclude(p3, write_ex(p3, [f"{self.rel}\tx"], header="path\treason"))
        p4 = self.tmp / "ex4.tsv"
        with self.assertRaises(AssertionError):
            I.load_exclude(p4, write_ex(p4, [f"{self.rel}\t "]))
        p5 = self.tmp / "ex5.tsv"
        with self.assertRaises(AssertionError):
            I.load_exclude(p5, write_ex(p5, [f"{self.rel}\ta", f"{self.rel}\tb"]))
        self.assertEqual(I.load_exclude(p, sha)[0]["reason"], "x")

    def test_main_checks_the_list_sha_after_the_ledger(self):
        led = self.root / "LEDGER_sudan.tsv"
        led.write_text("t\tindex\t开始\tx\n", encoding="utf-8")
        p = self.root / "ex.tsv"
        write_ex(p, [f"{self.rel}\tx"])
        out = self.root / "index_20261204T130000Z"
        with self.assertRaises(AssertionError):
            I.main(["--sud", str(self.root), "--out", str(out), "--exclude_list", str(p), "--exclude_sha", "0" * 64])
        self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
