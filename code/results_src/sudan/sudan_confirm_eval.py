# P5a Sudan confirmation (v2 scripts, prereg DRAFT v3): step "eval".  VM, CPU (changed from the Mac; Platt is no longer refitted and compared bit for bit).  WRITTEN, NOT RUN.  THE ONLY JUDGEMENT READ (prereg section 8).
# FPR-only external confirmation on two subsites (GS, SOR; pooled site only reported).  All data are negatives, so sensitivity is not defined: the frozen population() is called under
#   np.errstate and its sens_at / orac_unc / orac_own are replaced by sentinels (0.0); the sentinel fields are never read by the summaries (asserted with a recording dict).
# Passes (per site, 5 seeds x 200 draws = 1,000 rows per (site, eps, arm); the frozen loop m3_split_dev_eval.run_site_seed is IMPORTED, not copied):
#   pass 1 (frozen, unwrapped select_bound / k1_ub_alpha): rows S3, SPLIT6, B1u_c1s kept; B1u_c0, K1, K1vB rows are discarded inside run_pass (at least one asserted).
#   pass 2 (SPLIT6_DE): the same loop with SP.select_bound replaced IN MEMORY by a wrapper that returns ('b1u', W) from the original; its SPLIT6 rows become SPLIT6_DE.
#   There is no rule-correction arm anywhere in this file (prereg section 7).
# Judgement (prereg 5.2, eps 0.10, GS and SOR separately, arms S3 and SPLIT6_DE separately): C-1 coverage >= 0.88, C-2 no flag, C-3 cannot_certify <= 0.10.
# Report only: frozen SPLIT6 with its prediction check, B1u_c1s, pooled site, eps 0.05, patient-level ICC, two-stage sampling (11 patients x 2 images), source-threshold FPR if the
#   frozen Youden file was found.  No p_R; m3_splitr_dev_eval.py is not imported.
# --preflight: every check that needs no ledger line and writes nothing (frozen shas, key collision, Platt pins bit for bit + refit diagnostic <= 1e-6, infer directory).  Any failed check creates no output directory.
# Usage: python -I -B sudan_confirm_eval.py --preflight --construct_dir <dir> [--nihval_dir <a2ref>] --sp_json <sp.json> [--infer_dir <pulled dir>]
#        python -I -B sudan_confirm_eval.py --construct_dir .. --manifest_sha .. --full_report_sha .. --infer_dir .. --infer_sums_sha .. --nihval_dir .. --sp_json .. --out <runs/sudan_confirm_<UTC>> --ledger <LEDGER copy>
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sudan_caps  # noqa: E402,F401
import argparse  # noqa: E402
import contextlib  # noqa: E402
import csv  # noqa: E402
import json  # noqa: E402
from collections import Counter  # noqa: E402
from pathlib import Path  # noqa: E402
import numpy as np  # noqa: E402
import sudan_common as C  # noqa: E402

# ---- constants (written down; SPEC v2 section 4) ----------------------------------------------------------------------------------------------------------
SITE_KEY8, TWO_STAGE_KEY8 = 20261204, 20261205
DEV_ORDER = ("bbbc041_all", "mpidb_full", "lacuna_B", "mpidb_old", "m5_hcm", "sudan_gs", "sudan_sor", "sudan_pool")
SITES = ("sudan_gs", "sudan_sor", "sudan_pool")
SIDX = {"sudan_gs": 6, "sudan_sor": 7, "sudan_pool": 8}
SUBSITE_OF = {"sudan_gs": "GS", "sudan_sor": "SOR", "sudan_pool": None}
USED_KEY8 = frozenset({8, 31, 20261104})
USED_SIDX = frozenset({0, 1, 2, 5})
USED_SITE_INDEX = frozenset(range(5))
COV_MIN = 0.88          # frozen GATE_LO, m3_split_dev_eval.py:45
CC_MAX = 0.10           # ND-4
JUDGED_ARMS = ("S3", "SPLIT6_DE")
JUDGED_SITES = ("sudan_gs", "sudan_sor")
JUDGED_EPS = 0.10
ARM_ORDER = ("S3", "SPLIT6_DE", "SPLIT6", "B1u_c1s")      # order of the seed_ci rng consumption: arm -> site -> eps
KEEP_RULES = ("S3", "SPLIT6", "B1u_c1s")
SENTINEL_KEYS = ("sens", "dse", "dso")
N_ROWS_CELL = 1000
N_PATIENTS_2S, N_PER_PATIENT_2S = 11, 2
SP_BLOCKS = [(96, 97), (99, 102), (106, 110), (117, 123)]
M3_NAMES = ("m3_split_dev_eval", "m3_replay_lib", "m3_k12_dev_eval", "m3_stress", "m3_k1vb_dev_eval", "m3_k1v_precheck")
AUDIT = set()           # sentinel keys read through AuditRow


# ---- frozen code (imported by path; shas asserted first) ---------------------------------------------------------------------------------------------------
class Frozen:
    pass


_FROZEN = {}


def load_frozen(root):
    root = str(Path(root).resolve())
    if root in _FROZEN:
        return _FROZEN[root]
    C.assert_frozen_shas(root)                                  # all pins, before any import
    m3 = Path(root) / "results_src" / "m3"
    for sub in ("k2prep", "stress", "k1vb", "split"):
        p = str(m3 / sub)
        if p not in sys.path:
            sys.path.insert(0, p)
    import m3_replay_lib as L
    import m3_k12_dev_eval as E
    import m3_k1vb_dev_eval as VB
    import m3_k1v_precheck as KV
    import m3_split_dev_eval as SP
    import m3_stress as ST
    F = Frozen()
    F.root, F.L, F.E, F.VB, F.KV, F.SP, F.ST = root, L, E, VB, KV, SP, ST
    for mod, name in ((SP, "m3_split_dev_eval"), (L, "m3_replay_lib"), (E, "m3_k12_dev_eval"), (VB, "m3_k1vb_dev_eval"), (KV, "m3_k1v_precheck"), (ST, "m3_stress")):
        assert Path(mod.__file__).resolve() == C.frozen_path(root, name).resolve(), ("module was not imported from the pinned file", name, mod.__file__)
    assert tuple(C.SEEDS) == tuple(L.SEEDS), "seed lists differ"
    F.ORIG = dict(select_bound=SP.select_bound, population=L.population, fixed_sequence=L.fixed_sequence, b1u=L.b1u, seed_ci=E.seed_ci, split_to_seq=SP.split_to_seq)
    F.ORIG["k1_ub_alpha"] = VB.k1_ub_alpha         # read-only reference; the frozen function is never rebound anywhere in this file
    _FROZEN[root] = F
    return F


# ---- recording dict: proves the sentinel fields are never read by the summaries ---------------------------------------------------------------------------------
class AuditRow(dict):
    def __getitem__(self, k):
        if k in SENTINEL_KEYS:
            AUDIT.add(k)
        return dict.__getitem__(self, k)

    def get(self, k, default=None):
        if k in SENTINEL_KEYS:
            AUDIT.add(k)
        return dict.get(self, k, default)

    def values(self):
        AUDIT.update(SENTINEL_KEYS)
        return dict.values(self)

    def items(self):
        AUDIT.update(SENTINEL_KEYS)
        return dict.items(self)

    def copy(self):
        AUDIT.update(SENTINEL_KEYS)
        return dict.copy(self)


# ---- inputs ---------------------------------------------------------------------------------------------------------------------------------------
class SudanInputs:
    """load_site(seed, site) -> (s, y = 0, g = field_id) as L.population expects.  logits: {seed: (N, 2)}, field / subsite: arrays in manifest order."""
    def __init__(self, logits, field, subsite):
        self.logits, self.field, self.subsite = logits, np.asarray(field), np.asarray(subsite)

    def load_site(self, sd, site):
        assert site in SITES, ("unknown Sudan site", site)
        sub = SUBSITE_OF[site]
        mask = np.ones(len(self.field), bool) if sub is None else (self.subsite == sub)
        z = self.logits[sd][mask]
        return (z[:, 1] - z[:, 0]).astype(float), np.zeros(int(mask.sum()), dtype=np.int64), self.field[mask]


# ---- population wrapper ---------------------------------------------------------------------------------------------------------------------------------
@contextlib.contextmanager
def patched_population(F, log, tag=None):
    """Temporarily replace L.population by the wrapper; on exit restore it and assert it is the very same function object.  log receives one entry per call."""
    orig = F.ORIG["population"]
    assert F.L.population is orig

    def wrapped(inp, sd, site):
        log.append(dict(tag=tag, select_bound_is_original=F.SP.select_bound is F.ORIG["select_bound"], k1_ub_alpha_is_original=F.VB.k1_ub_alpha is F.ORIG["k1_ub_alpha"]))
        with np.errstate(divide="ignore", invalid="ignore"):
            pop = orig(inp, sd, site)
        new = dict(pop)
        new["sens_at"] = lambda k, t: 0.0
        new["orac_unc"] = {e: 0.0 for e in pop["orac_unc"]}
        new["orac_own"] = {k: 0.0 for k in pop["orac_own"]}
        for k in pop:
            if k not in ("sens_at", "orac_unc", "orac_own"):
                assert new[k] is pop[k], ("population key changed", k)
        return new
    F.L.population = wrapped
    try:
        yield
    finally:
        F.L.population = orig
        assert F.L.population is orig, "L.population was not restored"


@contextlib.contextmanager
def frozen_state(F, site, ndraw=None, splits=(6,)):
    """Same set-up as m5_confirm_e3.evaluate: L.DEV, L.SITECFG[site], L.M = 22, SP.SPLITS; everything restored afterwards."""
    keep = (tuple(F.L.DEV), dict(F.L.SITECFG), F.L.M, F.SP.SPLITS, F.L.NDRAW, F.SP.select_bound)
    try:
        F.L.DEV = tuple(DEV_ORDER)
        F.L.SITECFG[site] = (SITE_KEY8, SIDX[site])
        F.L.M = 22
        F.SP.SPLITS = tuple(splits)
        if ndraw is not None:
            F.L.NDRAW = ndraw
        yield
    finally:
        F.L.DEV, F.L.M, F.SP.SPLITS, F.L.NDRAW = keep[0], keep[2], keep[3], keep[4]
        F.L.SITECFG.clear()
        F.L.SITECFG.update(keep[1])
        F.SP.select_bound = keep[5]
        assert F.SP.select_bound is F.ORIG["select_bound"], "SP.select_bound was not restored"


def make_de_select_bound(orig):
    def de_select_bound(e_s, v_s, x_s, n_s, m_c, R_size):
        b, W = orig(e_s, v_s, x_s, n_s, m_c, R_size)      # W (and so the random stream) exactly as the frozen function; only the choice is fixed to b1u
        return "b1u", W
    return de_select_bound


def _snapshot(F, site):
    E, SP = F.E, F.SP
    keep_arm = {"S3", "B1u_c1s", "SPLIT6"}
    return dict(exc={k: Counter(v) for k, v in E.EXC.items() if k[2] in keep_arm}, deg={k: Counter(v) for k, v in E.DEG.items() if k[2] in keep_arm},
                drop={k: list(v) for k, v in E.DROP.items() if k[2] in keep_arm},
                chosen={k: dict(v) for k, v in SP.CHOSEN.items() if k[2] == "SPLIT6"}, c2={k: int(v) for k, v in SP.C2STOP.items() if k[2] == "SPLIT6"})


def run_pass(F, inp, site, platt, *, de, wrap=True, ndraw=None, seeds=None, log=None):
    """One pass of the frozen loop on one site.  Returns (rows, snap, n_discarded).  rows are plain dicts of S3, SPLIT6, B1u_c1s only."""
    log = log if log is not None else []
    with frozen_state(F, site, ndraw=ndraw):
        if de:
            F.SP.select_bound = make_de_select_bound(F.ORIG["select_bound"])
        F.E.EXC.clear(); F.E.DEG.clear(); F.E.DROP.clear(); F.SP.CHOSEN.clear(); F.SP.C2STOP.clear()
        allrows = []
        plog = []
        ctx = patched_population(F, plog, "de" if de else "frozen") if wrap else contextlib.nullcontext()
        with ctx:
            for sd in (seeds or F.L.SEEDS):
                allrows += F.SP.run_site_seed(inp, sd, site, platt[sd])
        snap = _snapshot(F, site)
    log.extend(plog)
    if wrap:
        assert len(plog) == len(seeds or F.L.SEEDS), "population wrapper was not called once per seed"
        assert all(x["k1_ub_alpha_is_original"] for x in plog), "VB.k1_ub_alpha is not the original object"
        assert all(x["select_bound_is_original"] is (not de) for x in plog), "SP.select_bound identity is wrong for this pass"
    kept = [r for r in allrows if r["rule"] in KEEP_RULES]
    n_disc = len(allrows) - len(kept)                    # B1u_c0, K1, K1vB rows: dropped here, never summarised, written or printed
    assert n_disc > 0, "the frozen loop must have produced rows that are discarded (B1u_c0, K1, K1vB)"
    assert {r["rule"] for r in kept} == set(KEEP_RULES), "only S3, SPLIT6, B1u_c1s may leave run_pass"
    return kept, snap, n_disc


def rows_key(r):
    return (r["seed"], r["draw"], r["eps"], r["rule"])


def assert_same_rows(a, b, what):
    A = {rows_key(r): r for r in a}
    B = {rows_key(r): r for r in b}
    assert set(A) == set(B) and len(A) == len(a), ("row sets differ", what)
    for k in A:
        assert A[k] == B[k], ("rows differ", what, k)


# ---- summaries (only FPR) -------------------------------------------------------------------------------------------------------------------------------
def summarise_fpr(F, R, eps, site, ckey, rng, snap):
    """m3_k12_dev_eval.summarise (lines 168-181) with the three sensitivity keys (sens, ds_own, ds_eps) removed; everything else as the frozen function.
    ckey = arm name under which the frozen counters were filed (SPLIT6 for both SPLIT6 and SPLIT6_DE)."""
    E = F.E
    fpr = np.array([r["fpr"] for r in R]); cert = np.array([r["cert"] for r in R]); ex = snap["exc"].get((site, eps, ckey), Counter()); nex = int(sum(ex.values()))
    cls = {}
    for c in ("c0", "c1s", "c2s", "uncertified"):
        S = [r for r in R if (not r["cert"] if c == "uncertified" else (r["cert"] and r["cand"] == c))]
        cls[c] = dict(n=len(S), coverage=(float(np.mean([r["fpr"] <= eps for r in S])) if S else None))
    dr = snap["drop"].get((site, eps, ckey), [])
    return dict(n=len(R), coverage=float((fpr <= eps).mean()), coverage_ci90_seedcluster=F.ORIG["seed_ci"](R, eps, rng), cannot_certify=float(1 - cert.mean()),
                fpr_mean=float(fpr.mean()), fpr_median=float(np.median(fpr)), fpr_sd_certified=(float(fpr[cert].std()) if cert.any() else None), by_class=cls,
                n_bound_exceptions=nex, exception_types=[[k, v] for k, v in ex.most_common(3)], flag=("exceptions>1%" if nex > E.EXC_SHARE * len(R) else None),
                n_se0=int(snap["deg"].get((site, eps, ckey), Counter()).get("se0", 0)), n_drop_over_5pct=int(snap["deg"].get((site, eps, ckey), Counter()).get("drop>5%", 0)),
                boot_drop_share_median=(float(np.median(dr)) if dr else None))


def add_extras(c, eps):
    """Report-only extras of SPEC 4.4 computed from cell values."""
    c["coverage_minus_090"] = c["coverage"] - 0.90
    c["eps_minus_fpr_mean"] = eps - c["fpr_mean"]
    n = c["n"]
    c["cand_share"] = {k: c["by_class"][k]["n"] / n for k in ("c0", "c1s", "c2s", "uncertified")}
    return c


def evaluate_all(F, inp, platt, *, ndraw=None, seeds=None, sites=SITES):
    """Both passes on every site, then all cells.  Returns dict(cells, bound_chosen, c2_bottleneck, discarded, identity_log, sentinel_fields_read)."""
    AUDIT.clear()
    L, E = F.L, F.E
    seeds = seeds or L.SEEDS
    nd = ndraw if ndraw is not None else L.NDRAW
    per_cell_rows = nd * len(seeds)
    rows, snaps, disc, ident = {}, {}, {}, []
    chosen, c2 = {}, {}
    for site in sites:
        p1, s1, d1 = run_pass(F, inp, site, platt, de=False, ndraw=ndraw, seeds=seeds, log=ident)
        p2, s2, d2 = run_pass(F, inp, site, platt, de=True, ndraw=ndraw, seeds=seeds, log=ident)
        for rule in ("S3", "B1u_c1s"):
            assert_same_rows([r for r in p1 if r["rule"] == rule], [r for r in p2 if r["rule"] == rule], (site, rule))
        for k, cnt in s2["chosen"].items():
            assert set(cnt) <= {"b1u"} and sum(cnt.values()) > 0, ("SPLIT6_DE chose a bound other than b1u", k, cnt)
        rows[(site, "S3")] = [r for r in p1 if r["rule"] == "S3"]
        rows[(site, "SPLIT6")] = [r for r in p1 if r["rule"] == "SPLIT6"]
        rows[(site, "B1u_c1s")] = [r for r in p1 if r["rule"] == "B1u_c1s"]
        rows[(site, "SPLIT6_DE")] = [dict(r, rule="SPLIT6_DE") for r in p2 if r["rule"] == "SPLIT6"]
        snaps[(site, "frozen")], snaps[(site, "de")] = s1, s2
        disc[site] = dict(pass1=d1, pass2=d2)
        for e, _ in L.SETTINGS:
            for arm in ARM_ORDER:
                n = sum(1 for r in rows[(site, arm)] if abs(r["eps"] - e) < 1e-12)
                assert n == per_cell_rows, ("rows per (site, eps, arm)", site, e, arm, n, per_cell_rows)
        for e, _ in L.SETTINGS:
            for k in L.CEN:
                chosen[f"SPLIT6|{site}|{e}|{k}"] = s1["chosen"].get((site, e, "SPLIT6", k), {})
                chosen[f"SPLIT6_DE|{site}|{e}|{k}"] = s2["chosen"].get((site, e, "SPLIT6", k), {})
                c2[f"SPLIT6|{site}|{e}|{k}"] = s1["c2"].get((site, e, "SPLIT6", k), 0)
                c2[f"SPLIT6_DE|{site}|{e}|{k}"] = s2["c2"].get((site, e, "SPLIT6", k), 0)
    cells = {}
    rng = np.random.default_rng(E.CI_SEED)                         # one stream, consumed in the order arm -> site -> eps
    for arm in ARM_ORDER:
        for site in sites:
            snap = snaps[(site, "de" if arm == "SPLIT6_DE" else "frozen")]
            ckey = "SPLIT6" if arm == "SPLIT6_DE" else arm
            for e, _ in L.SETTINGS:
                R = [AuditRow(r) for r in rows[(site, arm)] if abs(r["eps"] - e) < 1e-12]
                cells[(arm, site, e)] = add_extras(summarise_fpr(F, R, e, site, ckey, rng, snap), e)
    return dict(cells=cells, bound_chosen=chosen, c2_bottleneck=c2, discarded=disc, identity_log=ident, sentinel_fields_read=sorted(AUDIT), rows=rows)


# ---- judgement (written down; prereg 5.2) -------------------------------------------------------------------------------------------------------------------
def site_pass(cell):
    c1 = cell["coverage"] >= COV_MIN
    c2 = cell["flag"] is None
    c3 = cell["cannot_certify"] <= CC_MAX
    return dict(C1_coverage=bool(c1), C2_no_flag=bool(c2), C3_non_vacuous=bool(c3), passed=bool(c1 and c2 and c3), coverage=cell["coverage"],
                coverage_minus_090=cell["coverage"] - 0.90, cannot_certify=cell["cannot_certify"], flag=cell["flag"])


def arm_label(per_site, constructed):
    """Label per arm.  Order of precedence (see report, ambiguity A-5): not_confirmed > both_pass > one_pass_fail > coverage_ok_but_vacuous_fail > fail."""
    if any(s not in constructed for s in JUDGED_SITES):
        return "not_confirmed"
    ps = [per_site[s]["passed"] for s in JUDGED_SITES]
    if all(ps):
        return "both_pass"
    if any(ps):
        return "one_pass_fail"
    if all(per_site[s]["C1_coverage"] and per_site[s]["C2_no_flag"] for s in JUDGED_SITES):
        return "coverage_ok_but_vacuous_fail"
    return "fail"


def judge(cells, constructed=JUDGED_SITES):
    out = {}
    for arm in JUDGED_ARMS:
        per = {s: site_pass(cells[(arm, s, JUDGED_EPS)]) for s in JUDGED_SITES if s in constructed}
        out[arm] = dict(per_site=per, label=arm_label(per, set(constructed)), eps=JUDGED_EPS, COV_MIN=COV_MIN, CC_MAX=CC_MAX)
    return out


def prediction_check(cells, bound_chosen, sites=SITES):
    """Prereg 4.3, frozen SPLIT6 only: cannot_certify = 1.0, n_se0 = 3 x 1,000, bound_chosen all K1, no flag.  Written as observed vs expected; no verdict is hidden."""
    out = {}
    for site in sites:
        for e in (0.10, 0.05):
            c = cells[("SPLIT6", site, e)]
            bc = {k: bound_chosen[f"SPLIT6|{site}|{e}|{k}"] for k in ("c0", "c1s", "c2s")}
            exp_se0 = 3 * c["n"]
            out[f"{site}|{e}"] = dict(cannot_certify=c["cannot_certify"], cannot_certify_is_1=c["cannot_certify"] == 1.0, n_se0=c["n_se0"], n_se0_expected=exp_se0, n_se0_is_expected=c["n_se0"] == exp_se0,
                                      n_se0_expected_literal_3000=3000, bound_chosen=bc, bound_chosen_all_K1=all(set(v) == {"K1"} for v in bc.values()), flag=c["flag"], flag_is_none=c["flag"] is None,
                                      coverage=c["coverage"])
            out[f"{site}|{e}"]["all_match"] = bool(out[f"{site}|{e}"]["cannot_certify_is_1"] and out[f"{site}|{e}"]["n_se0_is_expected"] and out[f"{site}|{e}"]["bound_chosen_all_K1"]
                                                  and out[f"{site}|{e}"]["flag_is_none"])
    return out


# ---- report-only: patient-level ICC ----------------------------------------------------------------------------------------------------------------------------
def nested_anova(ind, field, patient):
    """Two-level (patient > field) random-effects ANOVA on a 0/1 indicator per object, unbalanced (Searle): variance components for objects within field (e),
    field within patient (f) and patient (p), method of moments, negatives clipped to 0.  Returns dict (None where undefined, never NaN)."""
    ind = np.asarray(ind, float); field = np.asarray(field); patient = np.asarray(patient)
    uf, first, finv = np.unique(field, return_index=True, return_inverse=True)
    nij = np.bincount(finv).astype(float); sij = np.bincount(finv, weights=ind)
    pf = patient[first]
    up, pinv = np.unique(pf, return_inverse=True)
    ni = np.bincount(pinv, weights=nij); si = np.bincount(pinv, weights=sij)
    N = float(nij.sum()); a = len(up); B = len(uf)
    out = dict(n_objects=int(N), n_fields=int(B), n_patients=int(a), sigma2_obj=None, sigma2_field_in_patient=None, sigma2_patient=None, icc_patient=None, icc_field_within_patient=None,
               icc_field_total=None)
    if a < 2 or B - a <= 0 or N - B <= 0:
        out["note"] = "degrees of freedom <= 0"
        return out
    pij = sij / nij; pi_ = si / ni; ybar = float(ind.sum() / N)
    SSe = float((nij * pij * (1 - pij)).sum()); SSf = float((nij * (pij - pi_[pinv]) ** 2).sum()); SSp = float((ni * (pi_ - ybar) ** 2).sum())
    MSe, MSf, MSp = SSe / (N - B), SSf / (B - a), SSp / (a - 1)
    sq_i = np.bincount(pinv, weights=nij ** 2)
    k1 = (N - float((sq_i / ni).sum())) / (B - a)
    k2 = (float((sq_i / ni).sum()) - float((nij ** 2).sum()) / N) / (a - 1)
    k3 = (N - float((ni ** 2).sum()) / N) / (a - 1)
    s_e = MSe
    s_f_raw = (MSf - MSe) / k1
    s_p_raw = (MSp - MSe - k2 * s_f_raw) / k3
    s_f, s_p = max(s_f_raw, 0.0), max(s_p_raw, 0.0)
    tot = s_e + s_f + s_p
    out.update(sigma2_obj=float(s_e), sigma2_field_in_patient=float(s_f), sigma2_patient=float(s_p))
    if tot > 0:
        out.update(icc_patient=float(s_p / tot), icc_field_within_patient=float(s_f / tot), icc_field_total=float((s_p + s_f) / tot))
    return out


def icc_report(F, inp, field_patient, sites=SITES):
    """Per seed: threshold = true (1 - eps) quantile of ALL site negatives of c0; indicator 1{s >= t}; nested ANOVA.  field_patient: {field_id: patient_id}."""
    out = {}
    log = []
    for site in sites:
        with frozen_state(F, site), patched_population(F, log, "icc"):
            for e, _ in F.L.SETTINGS:
                per = {}
                for sd in F.L.SEEDS:
                    pop = F.L.population(inp, sd, site)
                    t = float(np.quantile(pop["sneg"]["c0"], 1 - e))
                    ind = (pop["sc"]["c0"] >= t).astype(float)
                    g = pop["g"]
                    per[str(sd)] = nested_anova(ind, g, np.array([field_patient[f] for f in g]))
                keys = ("icc_patient", "icc_field_within_patient", "icc_field_total")
                mean = {k: (float(np.mean([v[k] for v in per.values()])) if all(v[k] is not None for v in per.values()) else None) for k in keys}
                out[f"{site}|{e}"] = dict(per_seed=per, mean_over_seeds=mean)
    return out


# ---- report-only: two-stage sampling (minimal loop) -------------------------------------------------------------------------------------------------------------
def check_own_verbatim(F):
    ref = Path(F.SP.__file__).read_text().splitlines()
    return C.check_verbatim(Path(__file__).read_text(), ref, "m3split", SP_BLOCKS)


def minimal_loop(FZ, pop, sd, site, *, rng_for, ndraw, sampler, consume_r12=False):
    """Minimal replacement of the frozen draw loop for S3 and SPLIT6_DE only.  Grid construction, ubf and candidate choice are the frozen lines (verbatim blocks, asserted);
    only L.b1u and L.fixed_sequence are called.  rng_for(d) -> generator for draw d; sampler(rng, fl) -> list of 22 fields; consume_r12 reproduces the frozen R1-2 stream
    consumption (used by the smoke test that compares with the frozen loop)."""
    L, SP = FZ.L, FZ.SP
    fl, fl_neg, fl_posv, fpr_at = pop["fl"], pop["fl_neg"], pop["fl_posv"], pop["fpr_at"]
    m = L.M; si = L.DEV.index(site); A3 = SP.A3; MS = 6; rows = []
    for d_ in range(ndraw):
        rng = rng_for(d_)
        F_drawn = sampler(rng, fl)
        assert len(F_drawn) == m, ("drawn fields", len(F_drawn))
        F = F_drawn                                   # the verbatim blocks below name the drawn fields F
        clicks = sum(len(fl_posv["c0"][f]) for f in F); ni = np.array([len(fl_neg["c0"][f]) for f in F])
        if consume_r12:
            # >>> verbatim m3split 96-97
            for eps, dl in L.SETTINGS:   # kept: consumes the stream exactly as REV-1 (R1-2 subsets)
                r_ = np.random.default_rng(int(rng.integers(1 << 30))); [r_.choice(n_, 2, replace=False) if n_ >= 2 else np.arange(n_) for n_ in ni]
            # <<<
        D = {}
        # >>> verbatim m3split 99-102
        for k in L.CEN:
            negs = [fl_neg[k][f] for f in F]; pooled = np.concatenate(negs); grid = np.unique(np.quantile(pooled, 1-np.arange(L.G)/L.G))[::-1]
            X = np.stack([ni[i]-np.searchsorted(negs[i], grid, side="left") for i in range(m)]).astype(float)
            posl = np.concatenate([fl_posv[k][f] for f in F]) if clicks > 0 else np.array([]); D[k] = (negs, pooled, grid, X, posl)
        # <<<
        perm = np.random.default_rng([SP.SPLIT_SEED, si, sd, d_]).permutation(m)
        cache = {}
        # >>> verbatim m3split 106-110
        def ubf(level, k, j, idx=None):
            key = (level, k, j, None if idx is None else tuple(idx))
            if key not in cache:
                cache[key] = L.b1u(D[k][3][:, j] if idx is None else D[k][3][idx, j], ni if idx is None else ni[idx], level)
            return cache[key]
        # <<<

        def rec(name, eps, k, t, cert, extra=None):
            rows.append(dict(site=site, seed=sd, draw=d_, eps=eps, rule=name, cand=k, cert=bool(cert), fpr=float(fpr_at(k, t)), ni=ni.tolist(), fields=[str(f) for f in F]))

        # >>> verbatim m3split 117-123
        def choose(T, eps, name, extra=None):
            cert_c = [k for k in L.CEN if T[k][1]]
            if not cert_c: rec(name, eps, "c0", T["c0"][0], False, (extra or {}).get("c0")); return
            if len(cert_c) == 1 or clicks == 0: ch = cert_c[0]
            else:
                sl = [(D[k][4] >= T[k][0]).mean() for k in cert_c]; mxs = max(sl); ch = cert_c[[i for i, v in enumerate(sl) if v == mxs][0]]
            rec(name, eps, ch, T[ch][0], True, (extra or {}).get(ch))
        # <<<
        Ls = sorted(perm[:MS].tolist()); Lc = sorted(perm[MS:].tolist())
        for eps, dl in L.SETTINGS:
            choose({k: L.fixed_sequence(D[k][2], lambda j, k=k: ubf(0.10/3, k, j), eps) for k in L.CEN}, eps, "S3")
            Ts = {}
            for k in L.CEN:
                def seq_fn(j, k=k, eps=eps):
                    xs = D[k][3][Ls, j]; c2 = float(xs.sum()/ni[Ls].sum()) <= eps
                    c1 = ubf(A3, k, j, Lc) <= eps
                    return SP.split_to_seq(bool(c1), bool(c2))
                Ts[k] = L.fixed_sequence(D[k][2], seq_fn, eps)
            choose({k: Ts[k][:2] for k in L.CEN}, eps, "SPLIT6_DE")
    return rows


def make_two_stage_sampler(field_patient, n_pat=N_PATIENTS_2S, per=N_PER_PATIENT_2S):
    """Eligible patients (>= per fields in the site population) sorted by id; draw n_pat without replacement, then per fields of each (no draw when a patient has exactly per)."""
    def sampler(rng, fl):
        by = {}
        for f in fl:
            by.setdefault(field_patient[f], []).append(f)
        elig = [p for p in sorted(by) if len(by[p]) >= per]
        assert len(elig) >= n_pat, ("fewer eligible patients than the draw needs", len(elig), n_pat)
        pts = rng.choice(len(elig), n_pat, replace=False)
        out = []
        for pi in pts:
            fs = by[elig[pi]]
            out += list(fs) if len(fs) == per else [fs[i] for i in rng.choice(len(fs), per, replace=False)]
        return out
    return sampler


def eligible_stats(fl, field_patient, per=N_PER_PATIENT_2S):
    by = Counter(field_patient[f] for f in fl)
    return dict(patients=len(by), eligible=sum(1 for v in by.values() if v >= per), excluded=sum(1 for v in by.values() if v < per))


def two_stage_report(F, inp, field_patient, *, ndraw=None, sites=SITES):
    out = {}
    log = []
    nd = ndraw if ndraw is not None else F.L.NDRAW
    for site in sites:
        with frozen_state(F, site, ndraw=ndraw), patched_population(F, log, "two_stage"):
            rows = []
            stats = None
            for sd in F.L.SEEDS:
                pop = F.L.population(inp, sd, site)
                stats = eligible_stats(pop["fl"], field_patient)
                rows += minimal_loop(F, pop, sd, site, rng_for=lambda d, sd=sd, site=site: np.random.default_rng([TWO_STAGE_KEY8, SIDX[site], sd, d]), ndraw=nd,
                                     sampler=make_two_stage_sampler(field_patient))
            for arm in ("S3", "SPLIT6_DE"):
                for e, _ in F.L.SETTINGS:
                    R = [r for r in rows if r["rule"] == arm and abs(r["eps"] - e) < 1e-12]
                    out[f"{arm}|{site}|{e}"] = dict(n=len(R), coverage=float(np.mean([r["fpr"] <= e for r in R])), cannot_certify=float(1 - np.mean([r["cert"] for r in R])),
                                                    patients=stats)
    return out


# ---- report-only: source-threshold FPR ----------------------------------------------------------------------------------------------------------------------------
def load_youden(path):
    """JSON {"41": thr, ..., "45": thr}: thresholds on the raw score s = logit1 - logit0 (assumed format; see report)."""
    d = json.load(open(path))
    assert set(d) == {str(s) for s in C.SEEDS}, "Youden file must hold one raw-score threshold per seed"
    return {int(k): float(v) for k, v in d.items()}


def source_threshold_fpr(inp, thr, sites=SITES):
    out = {}
    for site in sites:
        per = {}
        for sd in C.SEEDS:
            s, y, g = inp.load_site(sd, site)
            per[str(sd)] = float(np.mean(s >= thr[sd]))
        out[site] = dict(per_seed=per, mean=float(np.mean(list(per.values()))))
    return out


# ---- checks (all before any output directory) ------------------------------------------------------------------------------------------------------------------
def check_stream_keys(key8s=(SITE_KEY8, TWO_STAGE_KEY8), sidxs=tuple(SIDX.values()), site_idx=tuple(DEV_ORDER.index(s) for s in SITES)):
    assert not (set(key8s) & USED_KEY8), ("key8 collides with a development / M5 key", set(key8s) & USED_KEY8)
    assert not (set(sidxs) & USED_SIDX), ("sidx collides", set(sidxs) & USED_SIDX)
    assert not (set(site_idx) & USED_SITE_INDEX), ("site index collides", set(site_idx) & USED_SITE_INDEX)
    assert len(set(sidxs)) == len(sidxs) and len(set(site_idx)) == len(site_idx), "own keys are not distinct"
    return True


PLATT_DIAG_TOL = 1e-6


def platt_from_sp(sp_json_obj):
    """v2 change 1: the frozen Platt parameters are READ from sp.json (sha pinned) and must equal the M5 prereg pins bit for bit.  Constants vs a file only: independent of scipy."""
    out = {}
    for sd in C.SEEDS:
        got = tuple(float(x) for x in sp_json_obj["platt"][str(sd)])
        assert got == tuple(float(x) for x in C.PLATT_PINS[sd]), ("sp.json Platt differs from the M5 prereg pin", sd)
        out[sd] = got
    return out


def platt_diagnostic(refit, pins, tol=PLATT_DIAG_TOL):
    """Diagnostic only: max |refit - pin| over the five (a, b) pairs; STOP (AssertionError) if above tol (1e-6).  refit None -> 'not available' (pins still had to pass)."""
    if refit is None:
        return dict(status="not available", max_abs_diff=None, tol=tol)
    d = max(abs(float(refit[sd][i]) - float(pins[sd][i])) for sd in C.SEEDS for i in (0, 1))
    assert d <= tol, ("Platt refit on this machine differs from the pins by more than the tolerance", d, tol)
    return dict(status="ok", max_abs_diff=float(d), tol=tol)


def check_youden(youden_path, youden_sha):
    if not youden_path:
        assert not youden_sha, "--youden_sha given without --youden"
        return None
    assert youden_sha, "--youden needs --youden_sha (ND-8)"
    assert C.sha256_file(youden_path) == youden_sha, "Youden file sha differs from --youden_sha"
    return load_youden(youden_path)


def read_construct(construct_dir, manifest_sha, full_report_sha):
    d = Path(construct_dir)
    if manifest_sha:
        assert C.sha256_file(d / "manifest.csv") == manifest_sha, "manifest.csv sha differs from --manifest_sha"
    if full_report_sha:
        assert C.sha256_file(d / "full_report.json") == full_report_sha, "full_report.json sha differs from --full_report_sha"
    with open(d / "manifest.csv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert rows and all(r["label"] == "0" for r in rows), "bad manifest"
    rep = json.load(open(d / "full_report.json"))
    return rows, rep


def check_infer_dir(infer_dir, rows, infer_sums_sha=None):
    """SHA256SUMS lists exactly the files present, crop_sha256.txt equals the manifest row by row, ids equal the manifest, logits are (N, 2)."""
    D = Path(infer_dir)
    if infer_sums_sha:
        assert C.sha256_file(D / "SHA256SUMS") == infer_sums_sha, "pulled SHA256SUMS differs from --infer_sums_sha"
    sums = C.read_sums(D)
    expect = {"ids_sudan.npz", "crop_sha256.txt", "infer_record.json"} | {f"a2_s{sd}_sudan_logits.npz" for sd in C.SEEDS}
    assert set(sums) == expect, ("unexpected file set in the pulled directory", sorted(set(sums) ^ expect))
    got = [ln.split("  ", 1) for ln in (D / "crop_sha256.txt").read_text().splitlines()]
    assert [n for _, n in got] == [r["file"] for r in rows], "crop_sha256.txt rows differ from the manifest order"
    assert [h for h, _ in got] == [r["crop_sha256"] for r in rows], "crop_sha256.txt differs from the manifest crop shas"
    ids = np.load(D / "ids_sudan.npz")
    assert [str(x) for x in ids["crop_file"]] == [r["file"] for r in rows], "ids_sudan.npz crop_file differs from the manifest"
    assert [str(x) for x in ids["field"]] == [r["field_id"] for r in rows], "ids_sudan.npz field differs from the manifest"
    assert np.array_equal(ids["y"], np.zeros(len(rows))), "ids_sudan.npz y is not all 0"
    rec = json.load(open(D / "infer_record.json"))
    assert rec["n_crops"] == len(rows) and rec["seeds"] == list(C.SEEDS), "infer_record.json differs from the manifest"
    logits = {}
    for sd in C.SEEDS:
        z = np.load(D / f"a2_s{sd}_sudan_logits.npz")["logits"]
        assert z.shape == (len(rows), 2), ("logits shape", sd, z.shape)
        assert np.isfinite(z).all(), ("non-finite logits", sd)
        logits[sd] = z
    return logits, sums, rec


def jsonable(o):
    if isinstance(o, dict):
        return {(k if isinstance(k, str) else "|".join(str(x) for x in k) if isinstance(k, tuple) else str(k)): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(x) for x in o]
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    return o


def prechecks(a, F=None):
    """Everything that can fail before an output directory exists.  Returns a context dict."""
    F = F or load_frozen(a.root)
    ctx = dict(F=F, frozen_sha=C.assert_frozen_shas(a.root))
    check_stream_keys()
    ctx["verbatim_blocks"] = [list(b) for b in check_own_verbatim(F)]
    assert C.sha256_file(a.sp_json) == C.SP_JSON_SHA, "sp.json sha differs from the pin"
    sp = json.load(open(a.sp_json))
    platt = platt_from_sp(sp)                                     # the values used everywhere below: constants from sp.json == M5 prereg pins
    refit = None
    if a.nihval_dir and Path(a.nihval_dir).is_dir():
        nv = F.KV.load_nihval(a.nihval_dir)                       # asserts the six NIH validation shas; diagnostic only
        refit = {sd: F.KV.platt(*nv[sd]) for sd in F.L.SEEDS}
    ctx["platt_diagnostic"] = platt_diagnostic(refit, platt)
    ctx["platt"] = {str(k): list(map(float, v)) for k, v in platt.items()}
    ctx["platt_raw"] = platt
    ctx["youden"] = check_youden(a.youden, a.youden_sha)
    rows, rep = read_construct(a.construct_dir, a.manifest_sha, a.full_report_sha)
    ctx["rows"], ctx["full_report"] = rows, rep
    if a.infer_dir:
        ctx["logits"], ctx["infer_sums"], ctx["infer_record"] = check_infer_dir(a.infer_dir, rows, a.infer_sums_sha)
    return ctx


def run_eval(a, ctx):
    F = ctx["F"]
    rows = ctx["rows"]
    inp = SudanInputs(ctx["logits"], [r["field_id"] for r in rows], [r["subsite"] for r in rows])
    field_patient = {r["field_id"]: r["patient_id"] for r in rows}
    ps = ctx["full_report"]["per_subsite"]
    constructed = tuple(site for site, sub in (("sudan_gs", "GS"), ("sudan_sor", "SOR")) if ps[sub]["constructed"])
    assert constructed, "no subsite was constructed: nothing to judge"
    sites = constructed + (("sudan_pool",) if len(constructed) == 2 else ())      # the pooled site only exists when both subsites do
    res = evaluate_all(F, inp, ctx["platt_raw"], sites=sites)
    cells = res["cells"]
    assert all(c["n"] == N_ROWS_CELL for c in cells.values()), "a cell does not have exactly 1,000 rows"
    report_only = dict(icc_patient_level=icc_report(F, inp, field_patient, sites), two_stage_sampling=two_stage_report(F, inp, field_patient, sites=sites),
                       source_threshold_fpr=(source_threshold_fpr(inp, ctx["youden"], sites) if ctx["youden"] else "not reported"), sites_evaluated=list(sites))
    idl = res["identity_log"]
    return dict(cells=cells, judgement=judge(cells, constructed=constructed), prediction_check=prediction_check(cells, res["bound_chosen"], sites),
                bound_chosen=res["bound_chosen"], c2_bottleneck_points=res["c2_bottleneck"], report_only=report_only, discarded_rows=res["discarded"],
                identity_log_summary=dict(n_calls=len(idl), n_frozen_pass_calls=sum(1 for x in idl if x["tag"] == "frozen"),
                                          select_bound_original_in_frozen_pass=all(x["select_bound_is_original"] for x in idl if x["tag"] == "frozen"),
                                          select_bound_replaced_in_de_pass_only=all((not x["select_bound_is_original"]) for x in idl if x["tag"] == "de"),
                                          k1_ub_alpha_original_all=all(x["k1_ub_alpha_is_original"] for x in idl)),
                sentinel_fields_read=res["sentinel_fields_read"])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--preflight", action="store_true")
    ap.add_argument("--root", default=str(C.P5_ROOT))
    ap.add_argument("--construct_dir", required=True)
    ap.add_argument("--manifest_sha", default=None)
    ap.add_argument("--full_report_sha", default=None)
    ap.add_argument("--infer_dir", default=None)
    ap.add_argument("--infer_sums_sha", default=None)
    ap.add_argument("--nihval_dir", default=None, help="NIH validation fold dir on the VM; optional, diagnostic refit only (not available -> reported as such)")
    ap.add_argument("--sp_json", required=True)
    ap.add_argument("--youden", default=None)
    ap.add_argument("--youden_sha", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--ledger", default=None, help="a readable copy of <SUD>/LEDGER_sudan.tsv (the start line of step 'eval' must be present)")
    a = ap.parse_args(argv)
    if a.preflight:
        assert not a.out, "--preflight takes no --out"
        prechecks(a)
        print("preflight ok: frozen shas, key collision, own verbatim blocks, Platt from sp.json equal to the prereg pins (+ refit diagnostic if the NIH fold is present), construct and pulled directory; nothing written")
        return
    for k in ("out", "ledger", "manifest_sha", "full_report_sha", "infer_dir", "infer_sums_sha"):
        assert getattr(a, k), "--" + k + " is required for the real run"
    out = C.check_out_name(a.out, "sudan_confirm")
    C.require_ledger_open(a.ledger, "eval")                       # before any score is read
    ctx = prechecks(a)
    out.mkdir(parents=False)
    res = run_eval(a, ctx)
    F = ctx["F"]
    rep = dict(prereg="P5a_Sudan_confirmation_prereg (sealed version; sha recorded in the ledger before this run)", spec="P5a_Sudan_scoring_script_SPEC_v2", nature="one-time FPR-only confirmation",
               script_sha256=C.sha256_file(__file__), common_sha256=C.sha256_file(C.HERE / "sudan_common.py"), frozen_code_sha256=ctx["frozen_sha"], own_verbatim_blocks=ctx["verbatim_blocks"],
               pins=dict(sp_json=C.SP_JSON_SHA, manifest=a.manifest_sha, full_report=a.full_report_sha, infer_sums=a.infer_sums_sha, youden=a.youden_sha, gt=C.PIN_GT, png_sums=C.PIN_PNG_SUMS),
               stream=dict(key8=SITE_KEY8, two_stage_key8=TWO_STAGE_KEY8, sidx=SIDX, site_index={s: DEV_ORDER.index(s) for s in SITES}), platt=ctx["platt"], platt_source="sp.json (sha pinned) == M5 prereg pins, bit for bit", platt_refit_diagnostic=ctx["platt_diagnostic"],
               logits_sha256={str(sd): ctx["infer_sums"][f"a2_s{sd}_sudan_logits.npz"] for sd in C.SEEDS}, infer_dir_sha256sums=ctx["infer_sums"], construct_full_report=ctx["full_report"],
               settings=dict(COV_MIN=COV_MIN, CC_MAX=CC_MAX, JUDGED_ARMS=JUDGED_ARMS, JUDGED_SITES=JUDGED_SITES, JUDGED_EPS=JUDGED_EPS, n_rows_per_cell=N_ROWS_CELL),
               cells=res["cells"], judgement=res["judgement"], prediction_check=res["prediction_check"], bound_chosen=res["bound_chosen"], c2_bottleneck_points=res["c2_bottleneck_points"],
               report_only=res["report_only"], discarded_rows=res["discarded_rows"], identity_checks=res["identity_log_summary"], sentinel_fields_read=res["sentinel_fields_read"],
               discarded_note="B1u_c0, K1 and K1vB rows were computed inside the frozen loop and discarded unread; the rule-correction arm does not exist in this script")
    assert rep["sentinel_fields_read"] == [], ("a sentinel field was read", rep["sentinel_fields_read"])
    ic = rep["identity_checks"]
    assert ic["n_frozen_pass_calls"] > 0 and ic["select_bound_original_in_frozen_pass"] is True and ic["k1_ub_alpha_original_all"] is True and ic["select_bound_replaced_in_de_pass_only"] is True
    C.write_json_x(out / "sudan_confirm.json", jsonable(rep))
    C.write_sums(out)
    print("written", out / "sudan_confirm.json")
    print("sha256", C.sha256_file(out / "sudan_confirm.json"))


if __name__ == "__main__":
    main()
