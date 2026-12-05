# Unit tests of kgppi_bounds.py (SPEC_kgppi_v1.md c9f7bbce + 实验管理 v2 decisions: PPI and PPI++ are the published versions, DIFFt is the finite-population difference estimator).  Toy inputs only, no project data.  WRITTEN, NOT RUN: 实验管理 runs it on the VM.
# Usage: cd <scripts_v3> && python3 -B test_kgppi_bounds.py        (the file puts its own folder on sys.path, so -I also works: python3 -I -B <scripts_v1>/test_kgppi_bounds.py)
# Optional extra test (needs the repo): set KGPPI_RESULTS_SRC=<repo>/code/results_src to check that the KG variance V equals the sandwich V inside m3_w3_baselines.gee_ub.
import os, sys, unittest
from pathlib import Path
import numpy as np
from scipy.stats import beta as betad, norm, t as tdist

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kgppi_bounds as KB   # noqa: E402

D = 0.10


class TestKG(unittest.TestCase):
    def test_kg0_with_V_binomial_equals_clopper_pearson(self):
        # spec test 1.  p = 3/30 = 0.1, N = 30, V = p(1-p)/N gives n_star = N exactly (up to float rounding), x_df = 3, UB = Beta^{-1}(0.9; 4, 27) = plain Clopper-Pearson.
        N, p = 30, 3 / 30; V = p * (1 - p) / N
        d = KB.kg_from_V(p, V, N, 22, D, False)
        self.assertAlmostEqual(d["n_star"], N, places=9)
        self.assertAlmostEqual(d["ub"], float(betad.ppf(1 - D, 3 + 1, N - 3)), places=9)

    def test_kgdf_equals_kg0_when_m_minus_1_equals_N_minus_1(self):
        # spec test 2.  m = N = 5 fields with one negative each: x = (1,0,0,1,0), n = (1,1,1,1,1).  Hand: p = 0.4; sum (x - p n)^2 = 2 * 0.6^2 + 3 * 0.4^2 = 0.72 + 0.48 = 1.2;
        # V = m/(m-1) * 1.2 / N^2 = 1.25 * 1.2 / 25 = 0.06; n_star = 0.24 / 0.06 = 4 (<= N = 5, no cap); t_{N-1} = t_{m-1} so the df factor is 1; x_df = 1.6; UB = Beta^{-1}(0.9; 2.6, 2.4).
        x = [1, 0, 0, 1, 0]; n = [1] * 5
        a = KB.kg_detail(x, n, D, True); b = KB.kg_detail(x, n, D, False)
        self.assertAlmostEqual(a["V"], 0.06, places=12); self.assertAlmostEqual(a["n_star"], 4.0, places=9); self.assertAlmostEqual(a["df_factor"], 1.0, places=12)
        self.assertAlmostEqual(a["ub"], b["ub"], places=12); self.assertAlmostEqual(a["ub"], float(betad.ppf(1 - D, 2.6, 2.4)), places=9)

    def test_kgdf_ub_not_below_kg0(self):
        # spec test 3 (monotone): df factor (t_{N-1}/t_{m-1})^2 <= 1 when N >= m, so n_df <= n_star at the same p_hat and the Clopper-Pearson bound can only rise.
        cases = [([2, 0, 1], [10, 10, 10]), ([0, 0, 0], [10, 12, 9]), ([1, 3, 0, 2, 5, 1], [20, 25, 18, 30, 22, 19]), ([4, 0, 0, 0, 7], [40, 35, 50, 30, 45]), ([0, 1, 0, 0], [5, 5, 5, 5])]
        for x, n in cases:
            ua = KB.kg_ub(x, n, D, True); ub0 = KB.kg_ub(x, n, D, False)
            self.assertGreaterEqual(ua, ub0 - 1e-12, (x, n)); self.assertTrue(0.0 <= ub0 <= 1.0 and 0.0 <= ua <= 1.0)

    def test_hand_three_fields(self):
        # Hand example.  n = (10,10,10), x = (2,0,1): N = 30, X = 3, p = 0.1.  x - p n = (1,-1,0), sum of squares 2.  V = 3/2 * 2 / 900 = 1/300.
        # n_star = 0.1 * 0.9 / (1/300) = 27 (<= 30).  KG0: n_df = 27, x_df = 2.7, UB = Beta^{-1}(0.9; 3.7, 24.3).
        # KGdf: n_df = 27 * (t_{29,0.9} / t_{2,0.9})^2, x_df = 0.1 n_df, UB = Beta^{-1}(0.9; x_df + 1, n_df - x_df).
        x = [2, 0, 1]; n = [10, 10, 10]
        d0 = KB.kg_detail(x, n, D, False); d1 = KB.kg_detail(x, n, D, True)
        self.assertAlmostEqual(d0["V"], 1 / 300, places=12); self.assertAlmostEqual(d0["n_star"], 27.0, places=9); self.assertAlmostEqual(d0["x_df"], 2.7, places=9)
        self.assertAlmostEqual(d0["ub"], float(betad.ppf(0.9, 3.7, 24.3)), places=10)
        fac = (tdist.ppf(0.9, 29) / tdist.ppf(0.9, 2)) ** 2; self.assertAlmostEqual(d1["df_factor"], fac, places=12)
        self.assertAlmostEqual(d1["n_df"], 27 * fac, places=9); self.assertAlmostEqual(d1["ub"], float(betad.ppf(0.9, 0.1 * 27 * fac + 1, 27 * fac - 0.1 * 27 * fac)), places=10)
        self.assertGreater(d1["ub"], d0["ub"])

    def test_hand_zero_count_closed_form(self):
        # x = (0,0,0), n = (10,10,10): p = 0, V = 0 -> n_star = N = 30.  KG0: x_df = 0, UB = Beta^{-1}(0.9; 1, 30) = 1 - 0.1^(1/30) (Beta(1,b) has cdf 1 - (1-u)^b).
        d = KB.kg_detail([0, 0, 0], [10, 10, 10], D, False)
        self.assertAlmostEqual(d["n_star"], 30.0, places=12); self.assertAlmostEqual(d["ub"], 1 - 0.1 ** (1 / 30), places=10)

    def test_cap_and_all_exceed(self):
        # KG98 cap: a tiny V would give n_star = 0.25 / 1e-4 = 2500 > N = 30, capped to 30.
        d = KB.kg_from_V(0.5, 1e-4, 30, 3, D, False); self.assertAlmostEqual(d["n_star"], 30.0, places=12)
        # p_hat = 1: x_df >= n_df, UB = 1.
        self.assertEqual(KB.kg_ub([5, 5, 5], [5, 5, 5], D, True), 1.0); self.assertEqual(KB.kg_ub([5, 5, 5], [5, 5, 5], D, False), 1.0)

    def test_kg_variance_equals_gee_sandwich_variance(self):
        src = os.environ.get("KGPPI_RESULTS_SRC")
        if not src: self.skipTest("KGPPI_RESULTS_SRC not set")
        sys.path.insert(0, str(Path(src) / "m3" / "k2prep")); import m3_w3_baselines as W3
        x = np.array([2, 0, 1, 3, 1], float); n = np.array([10, 10, 12, 15, 9], float); m = len(n); N = n.sum(); p = x.sum() / N
        ub = W3.gee_ub(x, n); self.assertTrue(0 < ub < 1)
        V_gee = ((ub - p) / tdist.ppf(1 - D, m - 1)) ** 2
        self.assertAlmostEqual(KB.kg_detail(x, n, D, False)["V"], V_gee, places=12)


class TestPPI(unittest.TestCase):
    # Common hand dataset.  F = 6 site fields, zhat over all F = (1,...,6) (sum S = 21, s2_F ddof 1 = 17.5/5 = 3.5); m = 3 labelled fields, zhat_lab = (1,2,3), z_lab = (3,1,5); delta = 0.10.
    # e = z - zhat = (2,-1,2): mean 1, s2_m(e) = 3.   t_{2,0.9} = 0.8 / sqrt(0.18);  z_{0.9} = norm.ppf(0.9).
    ZALL = np.arange(1.0, 7.0); ZH = np.array([1.0, 2.0, 3.0]); Z = np.array([3.0, 1.0, 5.0]); F = 6; T2 = float(tdist.ppf(0.9, 2)); Z9 = float(norm.ppf(0.9))

    def test_t_crit_df2(self): self.assertAlmostEqual(self.T2, 0.8 / np.sqrt(0.18), places=10)

    def test_ppi_published_hand(self):
        # PPI (lambda = 1, iid fields, normal quantile, no fpc): T_hat = 21 + 6 * 1 = 27.  Var = F^2 [ s2_F/F + s2_m(e)/m ] = 36 [ 3.5/6 + 3/3 ] = 36 [ 7/12 + 1 ] = 21 + 36 = 57.  UB_T = 27 + z_{0.9} sqrt(57).
        ub, a = KB.ppi_ub_T(self.Z, self.ZH, self.ZALL, self.F, D)
        self.assertAlmostEqual(a["T_hat"], 27.0, places=12); self.assertAlmostEqual(a["SE"] ** 2, 57.0, places=9); self.assertAlmostEqual(ub, 27 + self.Z9 * np.sqrt(57), places=9)
        self.assertEqual(a["lam"], 1.0); self.assertFalse(a["zero_se"]); self.assertAlmostEqual(a["crit"], self.Z9, places=12)

    def test_diff_t_hand(self):
        # DIFFt (v1 "PPI"): T_hat = 27; SE = F sd(e)/sqrt(m) sqrt(1 - m/F) = 6 sqrt(3)/sqrt(3) sqrt(0.5) = sqrt(18); UB_T = 27 + t_{2,0.9} sqrt(18).
        ub, a = KB.diff_ub_T(self.Z, self.ZH, self.ZALL, self.F, D)
        self.assertAlmostEqual(a["T_hat"], 27.0, places=12); self.assertAlmostEqual(a["SE"] ** 2, 18.0, places=10); self.assertAlmostEqual(ub, 27 + self.T2 * np.sqrt(18), places=10)
        self.assertAlmostEqual(a["crit"], self.T2, places=12)

    def test_ppipp_published_hand(self):
        # PPI++: Cov_m(z, zhat) = [(0)(-1) + (-2)(0) + (2)(1)] / 2 = 1.  lambda = 1 / ((1 + 3/6) * 3.5) = 1 / 5.25 = 4/21 (published plug-in with s2_F(zhat)).
        # r = z - lambda zhat = (59/21, 13/21, 93/21), mean 55/21.  T_hat = (4/21) 21 + 6 (55/21) = 4 + 110/7 = 138/7.
        # r deviations * 21 = (4, -42, 38): sum of squares 3224 / 441, s2_m = 1612/441.  Var = 36 [ (16/441)(3.5)/6 + (1612/441)/3 ] = 36 [ 4/189 + 1612/1323 ] = 36 * 1640/1323 = 6560/147.  UB_T = T_hat + z_{0.9} sqrt(Var).
        ub, a = KB.ppipp_ub_T(self.Z, self.ZH, self.ZALL, self.F, D)
        self.assertAlmostEqual(a["lam"], 4 / 21, places=12); self.assertAlmostEqual(a["T_hat"], 138 / 7, places=10); self.assertAlmostEqual(a["SE"] ** 2, 6560 / 147, places=9)
        self.assertAlmostEqual(ub, 138 / 7 + self.Z9 * np.sqrt(6560 / 147), places=9)

    def test_ppipp_lambda_one_equals_ppi_exactly(self):
        # spec test 5 (now holds): PPI++ with lambda forced to 1 is PPI, T_hat, Var and UB identical.
        u1, a1 = KB.ppi_ub_T(self.Z, self.ZH, self.ZALL, self.F, D); u2, a2 = KB.ppipp_ub_T(self.Z, self.ZH, self.ZALL, self.F, D, lam=1.0)
        self.assertEqual(u1, u2); self.assertEqual(a1["T_hat"], a2["T_hat"]); self.assertEqual(a1["SE"], a2["SE"])
        # independent re-computation of PPI from the published formulas
        e = self.Z - self.ZH; var = 36 * (self.ZALL.var(ddof=1) / 6 + e.var(ddof=1) / 3); self.assertAlmostEqual(u1, (21 + 6 * e.mean()) + norm.ppf(0.9) * np.sqrt(var), places=10)
        # and when s2_F(zhat) = 0 the plug-in sets lambda_hat = 1, so PPI++ = PPI without forcing
        zc = np.full(6, 2.0); zhc = np.full(3, 2.0); v1, b1 = KB.ppi_ub_T(self.Z, zhc, zc, 6, D); v2, b2 = KB.ppipp_ub_T(self.Z, zhc, zc, 6, D)
        self.assertEqual(b2["lam"], 1.0); self.assertEqual(v1, v2)

    def test_diff_vs_ppi_differ_only_by_fpc_s2F_term_and_quantile(self):
        # Same T_hat.  Var_PPI = F^2 [ s2_F/F + s2_m(e)/m ];  Var_DIFFt = F^2 s2_m(e)/m (1 - m/F).  Difference = F s2_F + F s2_m(e) = 6 * 3.5 + 6 * 3 = 39 (= 57 - 18).  Quantiles: normal vs t_{m-1}.
        u_p, a_p = KB.ppi_ub_T(self.Z, self.ZH, self.ZALL, self.F, D); u_d, a_d = KB.diff_ub_T(self.Z, self.ZH, self.ZALL, self.F, D)
        self.assertEqual(a_p["T_hat"], a_d["T_hat"]); s2e = (self.Z - self.ZH).var(ddof=1)
        self.assertAlmostEqual(a_p["SE"] ** 2 - a_d["SE"] ** 2, 6 * self.ZALL.var(ddof=1) + 6 * s2e, places=9); self.assertAlmostEqual(a_p["SE"] ** 2 - a_d["SE"] ** 2, 39.0, places=9)
        self.assertNotEqual(a_p["crit"], a_d["crit"]); self.assertGreater(a_d["crit"], a_p["crit"])
        # remove the three differences from DIFFt: no fpc, plus the s2_F term, normal quantile -> PPI
        var = a_d["SE"] ** 2 / (1 - 3 / 6) + 36 * self.ZALL.var(ddof=1) / 6; self.assertAlmostEqual(u_p, a_d["T_hat"] + norm.ppf(0.9) * np.sqrt(var), places=9)
        # with s2_F(zhat) = 0, F -> large (fpc ~ 1) the two differ only by the quantile: compare with the same data and F = 10^6 (zhat constant)
        Fb = 10 ** 6; zb = np.full(Fb, 2.0); zh = np.full(3, 2.0); p2, ap2 = KB.ppi_ub_T_summary(self.Z, zh, float(zb.sum()), 0.0, Fb, D); d2, ad2 = KB.diff_ub_T_summary(self.Z, zh, float(zb.sum()), Fb, D)
        self.assertAlmostEqual(ap2["SE"] / ad2["SE"], 1 / np.sqrt(1 - 3 / Fb), places=9)

    def test_perfect_prediction(self):
        # spec test 4.  zhat = z on all 6 fields (z_all = (1,4,2,5,3,6)); labelled fields 0, 2, 5.  e = 0, so T_hat = sum zhat = 21 = T exactly for PPI, PPIpp(lambda = 1) and DIFFt.
        # DIFFt: SE = 0, UB_T = T, zero_se flagged.  PPI (published) keeps the s2_F(zhat)/F term: SE^2 = F s2_F = 6 * 3.5 = 21 (the published CI is not degenerate).
        zall = np.array([1.0, 4.0, 2.0, 5.0, 3.0, 6.0]); idx = [0, 2, 5]
        ud, ad = KB.diff_ub_T(zall[idx], zall[idx], zall, 6, D)
        self.assertEqual(ad["T_hat"], zall.sum()); self.assertEqual(ad["SE"], 0.0); self.assertEqual(ud, zall.sum()); self.assertTrue(ad["zero_se"])
        up, ap = KB.ppi_ub_T(zall[idx], zall[idx], zall, 6, D)
        self.assertEqual(ap["T_hat"], zall.sum()); self.assertAlmostEqual(ap["SE"] ** 2, 6 * zall.var(ddof=1), places=10); self.assertAlmostEqual(ap["SE"] ** 2, 21.0, places=10); self.assertTrue(ap["zero_se"])

    def test_ppipp_lambda_clipping(self):
        # spec test 6, clip at 0: z = (1,2,3), zhat_lab = (3,2,1), zhat_all = (3,2,1,4,5,6): Cov = -1 < 0 -> lambda = 0 -> labels-only mean estimator:
        # T_hat = F mean(z) = 12, Var = F^2 s2_m(z)/m = 36 * 1/3 = 12 (published, no fpc), UB_T = 12 + z_{0.9} sqrt(12).
        z = np.array([1.0, 2.0, 3.0]); zh = np.array([3.0, 2.0, 1.0]); zall = np.array([3.0, 2.0, 1.0, 4.0, 5.0, 6.0])
        ub, a = KB.ppipp_ub_T(z, zh, zall, 6, D)
        self.assertEqual(a["lam"], 0.0); self.assertAlmostEqual(a["T_hat"], 12.0, places=12); self.assertAlmostEqual(a["SE"] ** 2, 12.0, places=10); self.assertAlmostEqual(ub, 12 + self.Z9 * np.sqrt(12), places=10)
        self.assertAlmostEqual(a["T_hat"], 6 * z.mean(), places=12); self.assertAlmostEqual(a["SE"], 6 * z.std(ddof=1) / np.sqrt(3), places=12)
        # clip at 1: z = 10 zhat gives Cov = 10, lambda_raw = 10 / (1.5 * 3.5) = 1.90 -> 1
        _, b = KB.ppipp_ub_T(np.array([10.0, 20.0, 30.0]), self.ZH, self.ZALL, 6, D); self.assertEqual(b["lam"], 1.0)

    def test_summary_equals_array_version(self):
        S = float(self.ZALL.sum()); s2F = float(self.ZALL.var(ddof=1))
        self.assertEqual(KB.ppi_ub_T(self.Z, self.ZH, self.ZALL, 6, D)[0], KB.ppi_ub_T_summary(self.Z, self.ZH, S, s2F, 6, D)[0])
        self.assertEqual(KB.ppipp_ub_T(self.Z, self.ZH, self.ZALL, 6, D)[0], KB.ppipp_ub_T_summary(self.Z, self.ZH, S, s2F, 6, D)[0])
        self.assertEqual(KB.diff_ub_T(self.Z, self.ZH, self.ZALL, 6, D)[0], KB.diff_ub_T_summary(self.Z, self.ZH, S, 6, D)[0])

    def test_input_errors(self):
        with self.assertRaises(ValueError): KB.ppi_ub_T(self.Z, self.ZH, self.ZALL[:5], 6, D)
        with self.assertRaises(ValueError): KB.ppi_ub_T(self.Z[:1], self.ZH[:1], self.ZALL, 6, D)
        with self.assertRaises(ValueError): KB.kg_ub([1], [10], D, True)


class TestChooseUnion(unittest.TestCase):
    # Hand cases of the S3 union choice (v4).  Labelled positive scores per candidate: c0 (1,2,3,4), c1s (2,3,4,5), c2s (0,1,2,3); taus given by the fixed-sequence results T[k] = (tau, certified, j).
    CEN = ("c0", "c1s", "c2s"); D = {"c0": (0, 0, 0, 0, np.array([1.0, 2.0, 3.0, 4.0])), "c1s": (0, 0, 0, 0, np.array([2.0, 3.0, 4.0, 5.0])), "c2s": (0, 0, 0, 0, np.array([0.0, 1.0, 2.0, 3.0]))}

    def test_cases(self):
        import kgppi_common as KC
        T = {"c0": (2.0, False, -1), "c1s": (9.0, False, -1), "c2s": (5.0, False, -1)}
        self.assertEqual(KC.choose_union(self.CEN, T, self.D, 4), ("c0", 2.0, False))                      # none certified: fallback c0, its own largest-grid threshold, not certified
        T = {"c0": (2.0, False, -1), "c1s": (3.0, True, 4), "c2s": (5.0, False, -1)}
        self.assertEqual(KC.choose_union(self.CEN, T, self.D, 4), ("c1s", 3.0, True))                       # one certified
        # c0 at tau 2: share 3/4; c1s at tau 4: share 2/4; c2s at tau 1: share 3/4 -> tie c0 vs c2s -> c0 (order c0 > c1s > c2s)
        T = {"c0": (2.0, True, 3), "c1s": (4.0, True, 2), "c2s": (1.0, True, 5)}
        self.assertEqual(KC.choose_union(self.CEN, T, self.D, 4), ("c0", 2.0, True))
        # c1s at tau 2: share 4/4 beats c0 at tau 3 (2/4) and c2s at tau 2 (2/4)
        T = {"c0": (3.0, True, 3), "c1s": (2.0, True, 2), "c2s": (2.0, True, 5)}
        self.assertEqual(KC.choose_union(self.CEN, T, self.D, 4), ("c1s", 2.0, True))
        self.assertEqual(KC.choose_union(self.CEN, T, self.D, 0), ("c0", 3.0, True))                        # no labelled positives: first certified
        T = {"c0": (9.0, False, -1), "c1s": (4.0, True, 2), "c2s": (1.0, True, 5)}
        self.assertEqual(KC.choose_union(self.CEN, T, self.D, 4), ("c2s", 1.0, True))                       # c1s share 2/4, c2s share 3/4


class TestSimBlocks(unittest.TestCase):
    def test_parse_seeds_and_block(self):
        import kgppi_sim_eval as S
        self.assertEqual(S.parse_seeds("41-45"), [41, 42, 43, 44, 45]); self.assertEqual(S.parse_seeds("90"), [90])
        for bad in ("40-45", "41-91"):
            with self.assertRaises(SystemExit): S.parse_seeds(bad)
        # two realisations, coverage 0.9 and 0.8: mean 0.85, sd (ddof 1) = sqrt(2 * 0.05^2) = 0.0707107, MCSE = sd / sqrt(2) = 0.05; n = 400; lambda mean = (1.0 + 0.5) / 3 = 0.5
        mk = lambda cv: dict(coverage=cv, cannot_certify=0.1, sens=0.5, ds_eps=0.0, ds_own=-0.1, fpr_mean=0.05, _n=200, n_cert=180, z_cert=1, lam_sum=1.0 if cv > 0.85 else 0.5, lam_n=2 if cv > 0.85 else 1)
        class EB: seed_cluster_ci = staticmethod(lambda v: [min(v), max(v)])
        c = S.cell_from_records({41: mk(0.9), 42: mk(0.8)}, {41: {"ValueError": 2}, 42: {"ValueError": 2, "ZeroDivisionError": 2}}, {41: 3, 42: 4}, {41: 0, 42: 1}, EB)
        self.assertAlmostEqual(c["coverage"]["mean"], 0.85, places=12); self.assertAlmostEqual(c["coverage"]["mcse"], 0.05, places=12); self.assertEqual(c["n"], 400)
        self.assertAlmostEqual(c["mean_lambda_at_certified"], 0.5, places=12); self.assertEqual(c["exception_types"], [["ValueError", 4], ["ZeroDivisionError", 2]]); self.assertEqual(c["flag"], "exceptions>1%")
        self.assertEqual((c["n_zero_se_evaluations"], c["n_nonfinite_ub"], c["n_certified"], c["n_zero_se_at_certified"]), (7, 1, 360, 2)); self.assertIsNone(S.cell_from_records({}, {}, {}, {}, EB))


class TestGate(unittest.TestCase):
    def test_forbidden_arg_whole_words_only(self):
        import kgppi_common as KC
        for ok in ("<DATA>/simlink/run", "/x/primal/a.npz", "/runs/a2_iter1_mpidb_old_2026", "--workers"):
            self.assertFalse(KC.forbidden_arg(ok), ok)
        for bad in ("<DATA>/iml/a.npz", "<DATA>/IML_scores/a.npz", "PlasmoCount_run", "/x/m5/y", "/sudan_dir/a", "--out=/r8/x"):
            self.assertTrue(KC.forbidden_arg(bad), bad)


if __name__ == "__main__":
    unittest.main(verbosity=2)
