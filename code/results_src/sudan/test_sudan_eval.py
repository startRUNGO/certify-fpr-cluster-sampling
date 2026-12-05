# P5a Sudan smoke 5-11 (SPEC v2 section 6): the eval step on SYNTHETIC sites.  No Sudan file is read.  The FROZEN P5a code is imported by path from
# C.P5_ROOT (override: SUDAN_FROZEN_ROOT) after its sha256 is asserted; the tests skip if it is not there.  Draws per seed are reduced (ND) to keep the run short;
# everything else (5 seeds, m = 22, both eps, B = 999) is the frozen setting.
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ["SUDAN_THREADS"] = "1"      # explicit, same value in every test module (v2 change 3)
import sudan_caps  # noqa: E402,F401
import json  # noqa: E402
import re  # noqa: E402
import tempfile  # noqa: E402
import unittest  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402
try:
    import numpy as np  # noqa: E402
    import scipy  # noqa: E402,F401
    import sudan_common as C  # noqa: E402
    import sudan_confirm_eval as V  # noqa: E402
    import synth_data as S  # noqa: E402
except ImportError as e:
    raise unittest.SkipTest(f"numpy / scipy missing: {e}")

ROOT = Path(os.environ.get("SUDAN_FROZEN_ROOT", str(C.P5_ROOT)))
ND = 6
PLATT = {sd: (1.0 + 0.02 * i, -0.1 * i) for i, sd in enumerate(C.SEEDS)}      # fake, for the synthetic runs only
SITE = "sudan_gs"
SRC = Path(V.__file__).read_text()


def save_npz(path, **kw):
    with open(path, "xb") as fh:
        np.savez_compressed(fh, **kw)


def frozen():
    try:
        return V.load_frozen(ROOT)
    except AssertionError as e:      # missing file or sha mismatch
        raise unittest.SkipTest(f"frozen code not usable under {ROOT}: {e}")


def make_inputs(seed=7):
    syn = S.make_synth(seed=seed)
    return syn, V.SudanInputs(S.logits_from_scores(syn["s"]), syn["field"], syn["subsite"])


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.F = frozen()
        cls.syn, cls.inp = make_inputs()
        cls.before = (tuple(cls.F.L.DEV), dict(cls.F.L.SITECFG), cls.F.L.M, cls.F.SP.SPLITS, cls.F.L.NDRAW)


class TestStaticGuards(unittest.TestCase):
    """SPEC smoke 11 (static part): no corrected rule, no replaced k1_ub_alpha, no splitR."""
    def test_no_rule_correction_and_no_patching_of_k1_ub_alpha(self):
        self.assertIsNone(re.search(r"\bZh\b", SRC), "a branch returning the exact sum is not allowed (prereg section 7)")
        self.assertIsNone(re.search(r"k1_ub_alpha\s*=(?!=)", SRC))
        self.assertIsNone(re.search(r"\bVB\.[A-Za-z_0-9]+\s*=(?!=)", SRC))
        self.assertIsNone(re.search(r"\bSP\.(?!select_bound\b|SPLITS\b|CHOSEN\b|C2STOP\b)[A-Za-z_0-9]+\s*=(?!=)", SRC))
        self.assertNotIn("setattr", SRC)

    def test_select_bound_is_assigned_only_through_the_de_wrapper_and_its_restore(self):
        lines = [ln.strip() for ln in SRC.splitlines() if re.search(r"\bSP\.select_bound\s*=(?!=)", ln)]
        self.assertEqual(len(lines), 2, lines)
        self.assertTrue(all(("make_de_select_bound" in ln) or ("keep[5]" in ln) for ln in lines), lines)

    def test_no_splitr_import(self):
        self.assertNotIn("import m3_splitr", SRC)
        self.assertNotIn("SPR.", SRC)

    def test_judged_constants(self):
        self.assertEqual((V.COV_MIN, V.CC_MAX, V.JUDGED_EPS), (0.88, 0.10, 0.10))
        self.assertEqual(V.JUDGED_ARMS, ("S3", "SPLIT6_DE"))
        self.assertEqual(V.JUDGED_SITES, ("sudan_gs", "sudan_sor"))
        self.assertEqual(V.DEV_ORDER[5:], ("sudan_gs", "sudan_sor", "sudan_pool"))


class TestKeys(unittest.TestCase):
    def test_own_keys_pass(self):
        self.assertTrue(V.check_stream_keys())
        self.assertEqual([V.DEV_ORDER.index(s) for s in V.SITES], [5, 6, 7])
        self.assertEqual(list(V.SIDX.values()), [6, 7, 8])

    def test_collisions_are_refused(self):
        for kw in (dict(key8s=(8,)), dict(key8s=(31,)), dict(key8s=(20261104,)), dict(sidxs=(5, 6, 7)), dict(sidxs=(0, 7, 8)), dict(site_idx=(4, 5, 6)), dict(site_idx=(0, 5, 6)),
                   dict(sidxs=(6, 6, 7)), dict(site_idx=(5, 5, 6))):
            with self.assertRaises(AssertionError, msg=str(kw)):
                V.check_stream_keys(**kw)


class TestChecksBeforeAnyDirectory(unittest.TestCase):
    """SPEC smoke 10: every case must fail before an output directory exists."""
    def _infer_dir(self, n=4, bad_shape=False, bad_crop_line=False, extra_in_sums=False, fewer_in_sums=False, extra_file=False):
        d = Path(tempfile.mkdtemp()) / "pulled"
        d.mkdir()
        rows = [dict(file=f"GS/r0000_{i:03d}.png", field_id=f"GS|g1|a{i // 2}", crop_sha256=("%064x" % (i + 1))) for i in range(n)]
        save_npz(d / "ids_sudan.npz", crop_file=np.array([r["file"] for r in rows]), field=np.array([r["field_id"] for r in rows]), y=np.zeros(n, dtype=np.int64))
        C.write_x(d / "crop_sha256.txt", "".join(f"{('f' * 64) if (bad_crop_line and i == 1) else r['crop_sha256']}  {r['file']}\n" for i, r in enumerate(rows)))
        C.write_json_x(d / "infer_record.json", dict(n_crops=n, seeds=list(C.SEEDS)))
        for sd in C.SEEDS:
            save_npz(d / f"a2_s{sd}_sudan_logits.npz", logits=np.zeros((n, 3 if bad_shape else 2)))
        C.write_sums(d)
        if extra_in_sums:
            with open(d / "SHA256SUMS", "a") as fh:
                fh.write("0" * 64 + "  ghost.npz\n")
        if fewer_in_sums:
            lines = (d / "SHA256SUMS").read_text().splitlines()
            (d / "SHA256SUMS").write_text("\n".join(lines[:-1]) + "\n")
        if extra_file:
            (d / "stray.txt").write_text("x")
        return d, rows

    def test_clean_directory_passes(self):
        d, rows = self._infer_dir()
        logits, sums, rec = V.check_infer_dir(d, rows, C.sha256_file(d / "SHA256SUMS"))
        self.assertEqual(logits[41].shape, (4, 2))
        self.assertEqual(len(sums), 8)

    def test_every_bad_variant_is_refused(self):
        for kw in (dict(bad_shape=True), dict(bad_crop_line=True), dict(extra_in_sums=True), dict(fewer_in_sums=True), dict(extra_file=True)):
            d, rows = self._infer_dir(**kw)
            with self.assertRaises(AssertionError, msg=str(kw)):
                V.check_infer_dir(d, rows, None)

    def test_sums_file_sha_mismatch(self):
        d, rows = self._infer_dir()
        with self.assertRaises(AssertionError):
            V.check_infer_dir(d, rows, "0" * 64)

    def test_manifest_order_mismatch(self):
        d, rows = self._infer_dir()
        with self.assertRaises(AssertionError):
            V.check_infer_dir(d, list(reversed(rows)), None)

    def test_platt_comes_from_sp_json_and_must_equal_the_pins_bit_for_bit(self):
        sp = {"platt": {str(sd): list(C.PLATT_PINS[sd]) for sd in C.SEEDS}}
        got = V.platt_from_sp(sp)
        self.assertEqual(got, {sd: tuple(C.PLATT_PINS[sd]) for sd in C.SEEDS})
        sp["platt"]["43"][0] += 1e-12
        with self.assertRaises(AssertionError):
            V.platt_from_sp(sp)

    def test_platt_refit_diagnostic(self):
        pins = {sd: tuple(C.PLATT_PINS[sd]) for sd in C.SEEDS}
        self.assertEqual(V.platt_diagnostic(None, pins)["status"], "not available")
        near = {sd: (pins[sd][0] + 9e-8, pins[sd][1] - 9e-8) for sd in C.SEEDS}           # the 1e-7 scipy-level difference of M5 risk 17
        d = V.platt_diagnostic(near, pins)
        self.assertEqual(d["status"], "ok")
        self.assertLessEqual(d["max_abs_diff"], 1e-6)
        far = dict(near)
        far[44] = (pins[44][0] + 2e-6, pins[44][1])
        with self.assertRaises(AssertionError):
            V.platt_diagnostic(far, pins)
        exactly = dict(near)
        exactly[41] = (pins[41][0] + 1e-6, pins[41][1])
        V.platt_diagnostic(exactly, pins)                      # <= 1e-6 passes (at the limit up to float rounding)

    def test_youden_sha(self):
        d = Path(tempfile.mkdtemp())
        p = d / "youden.json"
        p.write_text(json.dumps({str(sd): 0.1 * i for i, sd in enumerate(C.SEEDS)}))
        self.assertIsNone(V.check_youden(None, None))
        self.assertEqual(sorted(V.check_youden(str(p), C.sha256_file(p))), list(C.SEEDS))
        with self.assertRaises(AssertionError):
            V.check_youden(str(p), "0" * 64)         # sha differs
        with self.assertRaises(AssertionError):
            V.check_youden(str(p), None)              # file without a pin
        with self.assertRaises(AssertionError):
            V.check_youden(None, "0" * 64)            # pin without a file
        p2 = d / "bad.json"
        p2.write_text(json.dumps({"41": 0.1}))
        with self.assertRaises(AssertionError):
            V.check_youden(str(p2), C.sha256_file(p2))

    def _args(self, d, **kw):
        a = ["--root", str(ROOT), "--construct_dir", str(d), "--nihval_dir", str(d), "--sp_json", str(d / "sp.json")]
        for k, v in kw.items():
            a += ["--" + k, str(v)]
        return a

    def test_wrong_sp_json_fails_before_the_directory_exists(self):
        frozen()
        d = Path(tempfile.mkdtemp())
        (d / "sp.json").write_text("{}")
        ledger = d / "L.tsv"
        ledger.write_text("t\teval\t开始\tx\n")
        out = d / "sudan_confirm_20261204T150000Z"
        with self.assertRaises(AssertionError):
            V.main(self._args(d, out=out, ledger=ledger, manifest_sha="0" * 64, full_report_sha="0" * 64, infer_dir=d, infer_sums_sha="0" * 64))
        self.assertFalse(out.exists())
        with self.assertRaises(AssertionError):
            V.main(["--preflight"] + self._args(d))

    def test_closed_ledger_fails_before_the_directory_exists(self):
        d = Path(tempfile.mkdtemp())
        (d / "sp.json").write_text("{}")
        ledger = d / "L.tsv"
        ledger.write_text("t\teval\t开始\tx\nt\teval\t完成\ty\n")
        out = d / "sudan_confirm_20261204T150001Z"
        with self.assertRaises(C.LedgerError):
            V.main(self._args(d, out=out, ledger=ledger, manifest_sha="0" * 64, full_report_sha="0" * 64, infer_dir=d, infer_sums_sha="0" * 64))
        self.assertFalse(out.exists())

    def test_real_run_needs_all_arguments(self):
        d = Path(tempfile.mkdtemp())
        with self.assertRaises(AssertionError):
            V.main(self._args(d, out=d / "sudan_confirm_20261204T150002Z"))


class TestWrapper(Base):
    def test_5_wrapper_leaves_S3_fpr_cert_cand_unchanged_on_all_negative_site(self):
        F = self.F
        wr = V.run_pass(F, self.inp, SITE, PLATT, de=False, wrap=True, ndraw=ND)[0]
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            raw = V.run_pass(F, self.inp, SITE, PLATT, de=False, wrap=False, ndraw=ND)[0]
        for rule in ("S3", "SPLIT6", "B1u_c1s"):
            a = {V.rows_key(r): r for r in wr if r["rule"] == rule}
            b = {V.rows_key(r): r for r in raw if r["rule"] == rule}
            self.assertEqual(set(a), set(b))
            for k in a:
                for f in ("fpr", "cert", "cand", "fields", "ni"):
                    self.assertEqual(a[k][f], b[k][f], (rule, k, f))
        s3 = [r for r in wr if r["rule"] == "S3"]
        self.assertTrue(all(r["sens"] == 0.0 and r["dse"] == 0.0 and r["dso"] == 0.0 for r in s3))
        self.assertTrue(any(np.isnan(r["sens"]) for r in raw), "the unwrapped frozen population has 0/0 sensitivity on an all-negative site")

    def test_wrapper_restores_everything(self):
        F = self.F
        V.run_pass(F, self.inp, SITE, PLATT, de=True, ndraw=2, seeds=[41])
        self.assertIs(F.L.population, F.ORIG["population"])
        self.assertIs(F.SP.select_bound, F.ORIG["select_bound"])
        self.assertIs(F.VB.k1_ub_alpha, F.ORIG["k1_ub_alpha"])
        self.assertEqual((tuple(F.L.DEV), dict(F.L.SITECFG), F.L.M, F.SP.SPLITS, F.L.NDRAW), self.before)

    def test_restores_after_an_exception(self):
        F = self.F
        class Boom:
            def load_site(self, sd, site):
                raise RuntimeError("boom")
        with self.assertRaises(RuntimeError):
            V.run_pass(F, Boom(), SITE, PLATT, de=True, ndraw=2, seeds=[41])
        self.assertIs(F.L.population, F.ORIG["population"])
        self.assertIs(F.SP.select_bound, F.ORIG["select_bound"])
        self.assertEqual((tuple(F.L.DEV), dict(F.L.SITECFG), F.L.M, F.SP.SPLITS, F.L.NDRAW), self.before)

    def test_6_unwrapped_run_equals_direct_frozen_call_on_a_site_with_positives(self):
        F = self.F
        pos = S.PosInputs(self.syn)
        rows = V.run_pass(F, pos, SITE, PLATT, de=False, wrap=False, ndraw=ND)[0]
        keep = (tuple(F.L.DEV), dict(F.L.SITECFG), F.L.M, F.SP.SPLITS, F.L.NDRAW)
        try:
            F.L.DEV = tuple(V.DEV_ORDER)
            F.L.SITECFG[SITE] = (V.SITE_KEY8, V.SIDX[SITE])
            F.L.M = 22
            F.SP.SPLITS = (6,)
            F.L.NDRAW = ND
            F.E.EXC.clear(); F.E.DEG.clear(); F.E.DROP.clear(); F.SP.CHOSEN.clear(); F.SP.C2STOP.clear()
            direct = []
            for sd in F.L.SEEDS:
                direct += F.SP.run_site_seed(pos, sd, SITE, PLATT[sd])
        finally:
            F.L.DEV, F.L.M, F.SP.SPLITS, F.L.NDRAW = keep[0], keep[2], keep[3], keep[4]
            F.L.SITECFG.clear(); F.L.SITECFG.update(keep[1])
        direct = [r for r in direct if r["rule"] in V.KEEP_RULES]
        self.assertEqual(len(rows), len(direct))
        V.assert_same_rows(rows, direct, "positives, unwrapped")
        self.assertTrue(any(r["cert"] for r in rows if r["rule"] == "S3"), "the positive site should certify at least sometimes")


class TestPrediction(Base):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.res = V.evaluate_all(cls.F, cls.inp, PLATT, ndraw=ND, sites=(SITE,))

    def test_7_frozen_split6_is_never_certified_on_an_all_negative_site(self):
        pc = V.prediction_check(self.res["cells"], self.res["bound_chosen"], (SITE,))
        for key, v in pc.items():
            self.assertEqual(v["cannot_certify"], 1.0, key)
            self.assertEqual(v["n_se0"], 3 * 5 * ND, key)          # 3 candidates x rows of the cell
            self.assertTrue(v["bound_chosen_all_K1"], (key, v["bound_chosen"]))
            self.assertIsNone(v["flag"], key)
            self.assertTrue(v["all_match"], key)
        self.assertEqual(self.res["cells"][("SPLIT6", SITE, 0.10)]["n"], 5 * ND)

    def test_9_de_pass_chooses_only_b1u_and_leaves_S3_alone(self):
        for k, cnt in self.res["bound_chosen"].items():
            if k.startswith("SPLIT6_DE|"):
                self.assertEqual(set(cnt), {"b1u"}, k)
                self.assertEqual(sum(cnt.values()), 5 * ND, k)
            else:
                self.assertEqual(set(cnt), {"K1"}, k)
        # evaluate_all asserted S3 / B1u_c1s rows of the two passes field by field; here the cells agree as well
        self.assertEqual(self.res["cells"][("S3", SITE, 0.10)]["n"], 5 * ND)
        d = self.res["discarded"][SITE]
        self.assertGreater(d["pass1"], 0)
        self.assertGreater(d["pass2"], 0)

    def test_frozen_pass_uses_the_original_objects(self):
        F = self.F
        log = self.res["identity_log"]
        frozen_calls = [x for x in log if x["tag"] == "frozen"]
        de_calls = [x for x in log if x["tag"] == "de"]
        self.assertEqual(len(frozen_calls), 5)
        self.assertEqual(len(de_calls), 5)
        self.assertTrue(all(x["select_bound_is_original"] and x["k1_ub_alpha_is_original"] for x in frozen_calls))
        self.assertTrue(all((not x["select_bound_is_original"]) and x["k1_ub_alpha_is_original"] for x in de_calls))
        for fn, name in ((F.SP.select_bound, "m3_split_dev_eval"), (F.VB.k1_ub_alpha, "m3_k1vb_dev_eval")):
            self.assertEqual(Path(fn.__code__.co_filename).resolve(), C.frozen_path(ROOT, name).resolve())
        self.assertIs(F.VB.k1_ub_alpha, F.ORIG["k1_ub_alpha"])
        self.assertIs(F.SP.select_bound, F.ORIG["select_bound"])

    def test_de_wrapper_returns_the_original_widths(self):
        F = self.F
        args = (np.array([0.1, -0.2, 0.3]), np.array([0.0, 0.1, -0.1]), np.array([1.0, 2.0, 3.0]), np.array([10.0, 12.0, 11.0]), 16, 17)
        b0, W0 = F.ORIG["select_bound"](*args)
        b1, W1 = V.make_de_select_bound(F.ORIG["select_bound"])(*args)
        self.assertEqual(b1, "b1u")
        self.assertEqual(W0, W1)
        self.assertIn(b0, ("b1u", "K1", "K1-v"))

    def test_11_json_has_no_nan_and_no_sentinel_was_read(self):
        self.assertEqual(self.res["sentinel_fields_read"], [])
        txt = json.dumps(V.jsonable(dict(cells=self.res["cells"], bound_chosen=self.res["bound_chosen"], c2=self.res["c2_bottleneck"])), allow_nan=False)
        self.assertIn("S3|sudan_gs|0.1", txt)
        for c in self.res["cells"].values():
            for k in ("sens", "ds_own", "ds_eps"):
                self.assertNotIn(k, c)
            self.assertTrue(set(("coverage_minus_090", "eps_minus_fpr_mean", "cand_share")) <= set(c))

    def test_summarise_fpr_equals_frozen_summarise_minus_the_three_keys(self):
        F = self.F
        rows, snap, _ = V.run_pass(F, self.inp, SITE, PLATT, de=False, ndraw=ND)          # E.EXC / DEG / DROP still hold this pass
        for arm in ("S3", "SPLIT6", "B1u_c1s"):
            for e in (0.10, 0.05):
                R = [r for r in rows if r["rule"] == arm and abs(r["eps"] - e) < 1e-12]
                fz = F.E.summarise(R, e, SITE, arm, np.random.default_rng(F.E.CI_SEED))
                mine = V.summarise_fpr(F, [V.AuditRow(r) for r in R], e, SITE, arm, np.random.default_rng(F.E.CI_SEED), snap)
                self.assertEqual(set(fz) - set(mine), {"sens", "ds_own", "ds_eps"})
                for k in mine:
                    self.assertEqual(mine[k], fz[k], (arm, e, k))

    def test_audit_row_records_sentinel_reads(self):
        V.AUDIT.clear()
        r = V.AuditRow(fpr=0.1, sens=0.0, dse=0.0, dso=0.0)
        r["fpr"]
        self.assertEqual(V.AUDIT, set())
        r["dse"]
        self.assertEqual(V.AUDIT, {"dse"})
        r.get("sens")
        self.assertEqual(V.AUDIT, {"dse", "sens"})
        V.AUDIT.clear()
        list(r.values())
        self.assertEqual(V.AUDIT, set(V.SENTINEL_KEYS))
        V.AUDIT.clear()


class TestTwoStage(Base):
    def test_8_degenerate_two_stage_loop_equals_frozen_S3_and_DE_rows(self):
        F = self.F
        seeds = [41, 42]
        fp = {f: f for f in np.unique(self.syn["field"])}              # one image per patient
        frozen_s3 = V.run_pass(F, self.inp, SITE, PLATT, de=False, ndraw=ND, seeds=seeds)[0]
        frozen_de = V.run_pass(F, self.inp, SITE, PLATT, de=True, ndraw=ND, seeds=seeds)[0]
        want = {}
        for r in frozen_s3:
            if r["rule"] == "S3":
                want[(r["seed"], r["draw"], r["eps"], "S3")] = r
        for r in frozen_de:
            if r["rule"] == "SPLIT6":
                want[(r["seed"], r["draw"], r["eps"], "SPLIT6_DE")] = r
        got = []
        with V.frozen_state(F, SITE, ndraw=ND), V.patched_population(F, [], "t"):
            for sd in seeds:
                pop = F.L.population(self.inp, sd, SITE)
                key8, sidx = F.L.SITECFG[SITE]
                rng = np.random.default_rng([20261022, key8, F.L.AI, sd, F.L.M, sidx])
                got += V.minimal_loop(F, pop, sd, SITE, rng_for=lambda d, rng=rng: rng, ndraw=ND, sampler=V.make_two_stage_sampler(fp, n_pat=22, per=1), consume_r12=True)
        self.assertEqual(len(got), len(want))
        for r in got:
            w = want[(r["seed"], r["draw"], r["eps"], r["rule"])]
            for f in ("cand", "cert", "fpr", "fields", "ni"):
                self.assertEqual(r[f], w[f], (r["rule"], r["seed"], r["draw"], r["eps"], f))
        self.assertTrue(any(r["cert"] for r in got), "the synthetic site should certify sometimes, otherwise this comparison is vacuous")

    def test_own_blocks_equal_the_frozen_lines(self):
        self.assertEqual(sorted(V.check_own_verbatim(self.F)), sorted(V.SP_BLOCKS))
        ref = Path(self.F.SP.__file__).read_text().splitlines()
        with self.assertRaises(AssertionError):
            C.check_verbatim(SRC.replace("1-np.arange(L.G)/L.G", "1-np.arange(L.G)/L.G2", 1), ref, "m3split", V.SP_BLOCKS)

    def test_sampler_draws_11_patients_with_2_fields(self):
        fl = [f for f in np.unique(self.syn["field"]) if f.startswith("GS|")]
        fp = self.syn["field_patient"]
        s = V.make_two_stage_sampler(fp)
        rng = np.random.default_rng([V.TWO_STAGE_KEY8, 6, 41, 0])
        out = s(rng, fl)
        self.assertEqual(len(out), 22)
        self.assertEqual(len(set(out)), 22)
        pats = [fp[f] for f in out]
        self.assertEqual(len(set(pats)), 11)
        self.assertTrue(all(pats.count(p) == 2 for p in set(pats)))
        out2 = s(np.random.default_rng([V.TWO_STAGE_KEY8, 6, 41, 0]), fl)
        self.assertEqual(out, out2)                                     # deterministic

    def test_sampler_needs_enough_eligible_patients(self):
        fl = ["GS|p%d|a" % i for i in range(5)]
        fp = {f: f.split("|")[1] for f in fl}
        with self.assertRaises(AssertionError):
            V.make_two_stage_sampler(fp)(np.random.default_rng(1), fl)

    def test_two_stage_report_runs_and_is_reproducible(self):
        fp = self.syn["field_patient"]
        a = V.two_stage_report(self.F, self.inp, fp, ndraw=3, sites=(SITE,))
        b = V.two_stage_report(self.F, self.inp, fp, ndraw=3, sites=(SITE,))
        self.assertEqual(a, b)
        self.assertEqual(a[f"S3|{SITE}|0.1"]["n"], 15)
        json.dumps(V.jsonable(a), allow_nan=False)
        self.assertEqual(V.eligible_stats(["a|p1|x", "a|p1|y", "a|p2|x"], {"a|p1|x": "p1", "a|p1|y": "p1", "a|p2|x": "p2"}), dict(patients=2, eligible=1, excluded=1))


class TestInputsAndJudgement(unittest.TestCase):
    def test_site_masks(self):
        syn, inp = make_inputs()
        n_gs = int((syn["subsite"] == "GS").sum())
        s, y, g = inp.load_site(41, "sudan_gs")
        self.assertEqual((len(s), len(y), len(g)), (n_gs, n_gs, n_gs))
        self.assertTrue(all(str(x).startswith("GS|") for x in g))
        self.assertTrue(np.array_equal(y, np.zeros(n_gs)))
        s2, _, g2 = inp.load_site(41, "sudan_pool")
        self.assertEqual(len(s2), len(syn["field"]))
        with self.assertRaises(AssertionError):
            inp.load_site(41, "m5_hcm")
        z = inp.logits[41]
        self.assertTrue(np.allclose(s2, z[:, 1] - z[:, 0]))

    @staticmethod
    def _cell(cov, cc, flag=None):
        return dict(coverage=cov, cannot_certify=cc, flag=flag)

    def _cells(self, gs, sor, arm="S3"):
        return {(arm, "sudan_gs", 0.1): self._cell(*gs), (arm, "sudan_sor", 0.1): self._cell(*sor),
                ("SPLIT6_DE", "sudan_gs", 0.1): self._cell(*gs), ("SPLIT6_DE", "sudan_sor", 0.1): self._cell(*sor)}

    def test_boundaries(self):
        self.assertTrue(V.site_pass(self._cell(0.88, 0.10))["passed"])
        self.assertFalse(V.site_pass(self._cell(0.8799, 0.10))["passed"])
        self.assertFalse(V.site_pass(self._cell(0.95, 0.1001))["passed"])
        self.assertFalse(V.site_pass(self._cell(0.95, 0.0, "exceptions>1%"))["passed"])

    def test_labels(self):
        both = ("sudan_gs", "sudan_sor")
        self.assertEqual(V.judge(self._cells((0.95, 0.0), (0.90, 0.05)), both)["S3"]["label"], "both_pass")
        self.assertEqual(V.judge(self._cells((0.95, 0.0), (0.80, 0.0)), both)["S3"]["label"], "one_pass_fail")
        self.assertEqual(V.judge(self._cells((0.95, 0.5), (0.90, 1.0)), both)["S3"]["label"], "coverage_ok_but_vacuous_fail")
        self.assertEqual(V.judge(self._cells((0.70, 0.0), (0.80, 0.0)), both)["S3"]["label"], "fail")
        self.assertEqual(V.judge(self._cells((0.95, 0.5), (0.80, 1.0)), both)["S3"]["label"], "fail")
        self.assertEqual(V.judge(self._cells((0.95, 0.0), (0.95, 0.0)), ("sudan_gs",))["S3"]["label"], "not_confirmed")
        self.assertEqual(V.judge(self._cells((0.95, 0.0), (0.95, 0.0)), ())["SPLIT6_DE"]["label"], "not_confirmed")

    def test_the_two_rules_are_judged_separately(self):
        cells = self._cells((0.95, 0.0), (0.95, 0.0))
        cells[("SPLIT6_DE", "sudan_sor", 0.1)] = self._cell(0.95, 1.0)
        j = V.judge(cells, ("sudan_gs", "sudan_sor"))
        self.assertEqual(j["S3"]["label"], "both_pass")
        self.assertEqual(j["SPLIT6_DE"]["label"], "one_pass_fail")

    def test_extras(self):
        c = dict(coverage=0.93, fpr_mean=0.07, n=10, by_class={"c0": dict(n=5), "c1s": dict(n=2), "c2s": dict(n=1), "uncertified": dict(n=2)})
        V.add_extras(c, 0.10)
        self.assertAlmostEqual(c["coverage_minus_090"], 0.03)
        self.assertAlmostEqual(c["eps_minus_fpr_mean"], 0.03)
        self.assertEqual(c["cand_share"], {"c0": 0.5, "c1s": 0.2, "c2s": 0.1, "uncertified": 0.2})


class TestIcc(unittest.TestCase):
    def test_pure_patient_effect(self):
        # 3 patients x 2 fields x 4 objects: patient 1 and 3 all ones, patient 2 all zeros -> no variation inside a patient
        ind, fld, pat = [], [], []
        for p, v in (("p1", 1), ("p2", 0), ("p3", 1)):
            for f in ("a", "b"):
                ind += [v] * 4
                fld += [f"{p}|{f}"] * 4
                pat += [p] * 4
        r = V.nested_anova(ind, fld, pat)
        self.assertAlmostEqual(r["icc_patient"], 1.0)
        self.assertAlmostEqual(r["icc_field_within_patient"], 0.0)
        self.assertAlmostEqual(r["icc_field_total"], 1.0)

    def test_pure_field_effect(self):
        ind, fld, pat = [], [], []
        for p in ("p1", "p2", "p3"):
            for f, v in (("a", 1), ("b", 0)):
                ind += [v] * 4
                fld += [f"{p}|{f}"] * 4
                pat += [p] * 4
        r = V.nested_anova(ind, fld, pat)
        self.assertAlmostEqual(r["icc_field_within_patient"], 1.0)
        self.assertAlmostEqual(r["icc_patient"], 0.0)

    def test_constant_indicator_gives_none_not_nan(self):
        r = V.nested_anova([0] * 24, [f"{p}|{f}" for p in "abc" for f in "xy" for _ in range(4)], [p for p in "abc" for f in "xy" for _ in range(4)])
        self.assertIsNone(r["icc_patient"])
        json.dumps(r, allow_nan=False)

    def test_too_few_degrees_of_freedom(self):
        r = V.nested_anova([0, 1, 0, 1], ["a|1", "a|1", "b|1", "b|1"], ["a", "a", "b", "b"])      # one field per patient: B - a = 0
        self.assertIsNone(r["icc_patient"])
        self.assertIn("note", r)

    def test_unbalanced_components_are_finite_and_in_range(self):
        rng = np.random.default_rng(0)
        fld, pat, ind = [], [], []
        for p in range(8):
            eff = rng.normal(0, 0.15)
            for f in range(int(rng.integers(2, 5))):
                n = int(rng.integers(5, 30))
                pr = float(np.clip(0.1 + eff + rng.normal(0, 0.05), 0.01, 0.9))
                ind += list((rng.random(n) < pr).astype(float))
                fld += [f"p{p}|f{f}"] * n
                pat += [f"p{p}"] * n
        r = V.nested_anova(ind, fld, pat)
        for k in ("icc_patient", "icc_field_within_patient", "icc_field_total"):
            self.assertTrue(0.0 <= r[k] <= 1.0, (k, r[k]))
        self.assertAlmostEqual(r["icc_field_total"], r["icc_patient"] + r["icc_field_within_patient"])


class TestYoudenReport(unittest.TestCase):
    def test_source_threshold_fpr(self):
        syn, inp = make_inputs()
        thr = {sd: 0.5 for sd in C.SEEDS}
        out = V.source_threshold_fpr(inp, thr, ("sudan_gs",))
        s, _, _ = inp.load_site(41, "sudan_gs")
        self.assertAlmostEqual(out["sudan_gs"]["per_seed"]["41"], float(np.mean(s >= 0.5)))


if __name__ == "__main__":
    unittest.main()
