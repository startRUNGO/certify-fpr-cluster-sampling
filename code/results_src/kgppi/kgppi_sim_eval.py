# P5a extra baselines, run R2 (SPEC_kgppi_v1.md, sha256 prefix c9f7bbce): KGdf / KG0 / PPI / PPIpp / DIFFt added to the SIMW3 simulation framework (E10 10 cells + E12 24 cells), 5 realisations x 200 draws of m = 22 fields,
#   eps in {0.10, 0.05}, candidate c1s only (as SIMW3), delta = 0.10, REV-1 fixed-sequence test.  Modelled on simw3_baselines.py.  Synthetic only: no project data.  WRITTEN, NOT RUN, until 实验管理 approves.
# NATURE: comparison baselines; no rule, constant, stream or baseline definition is changed; nothing is selected; every cell is reported.  Data generation (E10 make_site, E12 make_site2, two-stage sampler for the four C2 cells) and the
#   draw stream are exactly those of simw3_baselines.py; the draw loop is kgppi_common.replay_kgppi (copy of m3_replay_lib.replay with the field-sampler hook, as simw3_baselines.replay_hook).  Bound formulas: kgppi_bounds.py.
# PPI inputs: AllCells (m3_k12_dev_eval) over ALL F fields of the synthetic site (unlabelled quantities c_f, g_f(tau)), as in run R1.  CB and BB are not run here (they are in the stored SIMW3).  GEE_c1s IS run (anchor).
# Rules: S3, B1u_c0, B1u_c1s, GEE_c1s (anchors / reference), KGdf_c1s, KG0_c1s, PPI_c1s, PPIpp_c1s (published, normal), DIFFt_c1s (finite-population difference estimator, t).
# Anchors (exit 3, nothing written): pins of every imported module (TO_FILL = refuse) and of the anchor files (e10_json, e12_rows: pins copied from simw3_baselines.FILE_PINS; the stored SIMW3 rows: --simw3_rows_sha256);
#   (b) make_site2 neutral == make_site bit for bit; (c) kgppi_common.replay_kgppi with the uniform sampler equals m3_replay_lib.replay row for row on E10 cell 0, seed 41, 5 draws, for S3, B1u_c0, B1u_c1s and GEE_c1s;
#   (d) every S3 / B1u_c0 / B1u_c1s row of every E12 cell run equals the stored E12 row (exactly); (e) E10 cells run with 5 x 200: S3 and B1u_c1s per-realisation coverage, cannot-certify, ds_own equal e10.json within 1e-12;
#   (f) EXTRA: every GEE_c1s row of this run equals the stored SIMW3 GEE_c1s row (cert, cand, fpr, sens, dse, dso exactly).
# Output per design, cell, rule, eps: n, coverage, cannot_certify, sens, ds_eps, ds_own, fpr_mean (mean, per-realisation values, MC SE), coverage binomial SE and seed-cluster 90% interval, exceptions, flag, zero_se counters, mean lambda (PPIpp).
#   New directory kgppi_sim_<UTC yyyymmddThhmmssZ>: kgppi_sim_summary.json, kgppi_sim_rows.json (per draw, without ni / fields), SHA256SUMS; 'x' mode, allow_nan=False.
# Usage: python3 -I -B kgppi_sim_eval.py --results_src <repo>/code/results_src --e10_json <ebatch_e10.json> --e12_rows <out_e12/e12_rows.json> --simw3_rows <simw3_dir/simw3_rows.json> --simw3_rows_sha256 <hex>
#        --out <parent>/kgppi_sim_<UTC> [--workers 8] [--cells e10:0,3;e12:19] [--reps 5] [--ndraw 200]
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[_k] = "1"
import argparse, hashlib, json, re, sys, time
from collections import Counter, defaultdict
from multiprocessing import get_context
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import kgppi_common as KC   # noqa: E402

# Pins copied from simw3_baselines.py (PINS, FILE_PINS) and filled by 实验管理 for m3_k12_dev_eval (v2); the e10_synth pin 00be97b1 is the ORIGINAL file on the VM (the public repo copy is redacted, differs by design); a "TO_FILL" value would make the script refuse to run.
PINS = {"m3_replay_lib": "ed9d1f17701c9f30e92df0152a1c10bec6f7ee2d2bc392e65d617962ff0081de", "m3_w3_baselines": "249be3977f9c7e06dbcaea0830baef92a0fb65b7430d7c802a457cb0c809c20e",
        "e10_synth": "00be97b1f15a0fd5ac7c03b06d41f6adc0ac44a2c11b165e54748fbe68f7e08e", "e12_stress": "aef3570877fdf7427fb469d4e99d3341547342bb36fb86366e47c69b971ccd59",
        "ebatch_lib": "359b6bce2dfdbf50a2acb8b909d631ab40d445447275915e2318e70981ef007f", "m3_k12_dev_eval": "0091a3337074a227e404f0585966b87a9f5e9e55cfbb8dd766df7e4618893b67"}
FILE_PINS = {"e10_json": "a25bc85c40a9b85c742444deb16b704107deb399f49b1cb15d9c94d6a79e9bc8", "e12_rows": "ece7c768005f0a8b79e0e4a883a1a50dc9f6f70e5b70995e4ece4d9949d54a20"}
EPSS = (0.10, 0.05); M = 22; SITE = "bbbc041_all"; CAND = "c1s"; DESIGN_CODE = {"e10": 10, "e12": 12}; N_CELLS = {"e10": 10, "e12": 24}
ANCHOR_RULES = ("S3", "B1u_c0", "B1u_c1s"); CORE = KC.CORE; RULES = KC.rules_for((CAND,)); ALL_RULES = list(ANCHOR_RULES) + [r[0] for r in RULES] + [r[0] for r in KC.K3_RULES]
OUT_RE = re.compile(r"^kgppi_sim_\d{8}T\d{6}Z$"); MAX_WORKERS = 16
_MOD = {}


class AnchorError(Exception): pass


def sha(p):
    if not Path(p).is_file(): return None
    with open(p, "rb") as fh: return hashlib.sha256(fh.read()).hexdigest()


def mods(results_src=None):
    """Imports once per process.  e10_synth sets the thread variables to 8 when imported; they are set back to 1 for any child."""
    if not _MOD:
        R = Path(results_src)
        sys.path[:0] = [str(R / "e10"), str(R / "e12"), str(R / "e_batch"), str(R / "m3" / "k2prep")]
        import e10_synth as E10, e12_stress as E12, m3_replay_lib as L, m3_w3_baselines as W3, ebatch_lib as EB, m3_k12_dev_eval as E
        for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[_k] = "1"
        if W3.L is not L or E.L is not L: raise AnchorError("modules did not import the same m3_replay_lib")
        _MOD.update(E10=E10, E12=E12, L=L, W3=W3, EB=EB, E=E, src=str(R))
    return _MOD


def _init(results_src): mods(results_src)


def check_pins():
    m = mods(); files = {"m3_replay_lib": m["L"], "m3_w3_baselines": m["W3"], "e10_synth": m["E10"], "e12_stress": m["E12"], "ebatch_lib": m["EB"], "m3_k12_dev_eval": m["E"]}
    unfilled = [n for n in files if PINS[n] == "TO_FILL"]
    if unfilled: raise AnchorError(("pin not filled (TO_FILL), refusing to run", unfilled))
    bad = [n for n, mod in files.items() if sha(mod.__file__) != PINS[n]]
    if bad: raise AnchorError(("module differs from its pin", bad))


class Synth:
    used = {}

    def __init__(self, sites): self.sites = sites

    def load_site(self, sd, st): return self.sites[sd]


def cell_spec(design, ci):
    m = mods(); return m["E10"].cells(False)[ci] if design == "e10" else m["E12"].cells()[ci]


def site_for(design, ci, sd):
    """The synthetic site of one realisation, exactly as simw3_baselines.site_for, and the field sampler (None = uniform)."""
    m = mods(); E10, E12 = m["E10"], m["E12"]; cell = cell_spec(design, ci)
    if design == "e10":
        s, y, g = E10.make_site(np.random.default_rng([20261103, 10, ci, sd, 0]), **cell); return (s, y, g), None
    s, y, g, slide_of, _ = E12.make_site2(E10, np.random.default_rng(E12.stream(ci, sd, 0)), cell["tau"], cell["r"], cell["pi"], cell["tail"], cell["F"], cell["size_sigma"], cell["rare"], cell["slides"])
    smp = None if cell["two_stage"] is None else E12.two_stage_sampler(slide_of, cell["slides"][0], cell["two_stage"])
    return (s, y, g), smp


def run_task(args):
    """One realisation of one cell: all rules on its draws.  Returns compact rows (without ni and fields), the bound exceptions / zero-SE counts and the run time."""
    design, ci, sd, ndraw, npz = args; m = mods(); L = m["L"]; L.M = M; L.NDRAW = ndraw; t0 = time.time()
    site, smp = site_for(design, ci, sd); stats = KC.Stats(); inp = Synth({sd: site})
    probe = dict(do_b=False, n_a=0, n_b=0, bad=[]) if sd == 41 else None
    rows = KC.replay_kgppi(L, m["E"].AllCells, m["W3"], inp, sd, SITE, smp or KC.uniform_sampler, RULES, stats, probe=probe, E=m["E"], k3=KC.K3_RULES)
    if probe is not None: probe.pop("cells", None)
    rows = [dict({k: v for k, v in r.items() if k != "site"}, design=design, cell=ci) for r in rows]
    if npz: return dict(design=design, cell=ci, seed=sd, cols=to_cols(rows), stats=stats.dump(), probe=probe, seconds=time.time() - t0)      # v5: columnar, rows are not kept
    return dict(design=design, cell=ci, seed=sd, rows=rows, stats=stats.dump(), probe=probe, seconds=time.time() - t0)


def anchor_b():
    m = mods(); E10, E12 = m["E10"], m["E12"]
    for kw in (dict(tau=0.5, r=100, pi=0.05, tail="normal", F=300), dict(tau=0.0, r=20, pi=0.2, tail="t5", F=60)):
        x1 = E10.make_site(np.random.default_rng([1, 2, 3]), kw["tau"], kw["r"], kw["pi"], kw["tail"], F=kw["F"]); x2 = E12.make_site2(E10, np.random.default_rng([1, 2, 3]), **kw)[:3]
        if not all(np.array_equal(u, v) for u, v in zip(x1, x2)): raise AnchorError(("b: make_site2 with neutral parameters differs from make_site", kw))


def anchor_c():
    """kgppi_common.replay_kgppi (uniform sampler) vs the library replay with GEE_c1s as extra rule: S3, B1u_c0, B1u_c1s, GEE_c1s rows exactly equal."""
    m = mods(); L, W3, E = m["L"], m["W3"], m["E"]; L.M = M; keep = L.NDRAW; L.NDRAW = 5
    try:
        site, _ = site_for("e10", 0, 41)
        lib = L.replay(Synth({41: site}), 41, SITE, extra={"GEE_c1s": (CAND, lambda x, n, ctx: W3.gee_ub(x, n))})[0]
        mine = KC.replay_kgppi(L, E.AllCells, W3, Synth({41: site}), 41, SITE, KC.uniform_sampler, RULES, KC.Stats())
    finally: L.NDRAW = keep
    names = set(ANCHOR_RULES) | {"GEE_c1s"}; kk = lambda r: (r["draw"], r["eps"], r["rule"])
    A = {kk(r): r for r in lib if r["rule"] in names}; B = {kk(r): r for r in mine if r["rule"] in names}
    if set(A) != set(B) or len(A) != 5 * 2 * len(names) or not all(all(A[k][f] == B[k][f] for f in CORE) for k in A): raise AnchorError(("c: replay_kgppi differs from m3_replay_lib.replay", len(A), len(B)))
    return len(A)


def anchor_d(results, e12_rows_path):
    with open(e12_rows_path) as fh: stored = json.load(fh)
    KC.require_keys(stored, ("cell", "seed", "draw", "eps", "rule") + CORE, "e12_rows.json", AnchorError)
    ref = {(r["cell"], r["seed"], r["draw"], round(r["eps"], 6), r["rule"]): r for r in stored if r["rule"] in ANCHOR_RULES}; n = 0
    for t in results:
        if t["design"] != "e12": continue
        for r in t["rows"]:
            if r["rule"] not in ANCHOR_RULES: continue
            s = ref.get((r["cell"], r["seed"], r["draw"], round(r["eps"], 6), r["rule"]))
            if s is None or not all(s[f] == r[f] for f in CORE): raise AnchorError(("d: E12 row differs from the stored row", r["cell"], r["seed"], r["draw"], r["eps"], r["rule"]))
            n += 1
    return n


def anchor_e(summary, e10_json_path, reps, ndraw):
    if reps != 5 or ndraw != 200: return "not_applicable (non-default size)"
    with open(e10_json_path) as fh: e10 = json.load(fh)
    KC.require_keys(e10, ("reps", "ndraw", "cells"), "e10 json", AnchorError); KC.require_keys(e10["cells"], ("0",), "e10 json cells", AnchorError); KC.require_keys(e10["cells"]["0"], ("library_rules",), "e10 json cells[\"0\"]", AnchorError)
    KC.require_keys(e10["cells"]["0"]["library_rules"], ("S3|0.1", "B1u_c1s|0.1"), "e10 json cells[0].library_rules", AnchorError); KC.require_keys(e10["cells"]["0"]["library_rules"]["S3|0.1"], ("coverage_per_realisation", "cannot_certify", "ds_own"), "e10 library_rules[S3|0.1]", AnchorError)
    if e10["reps"] != 5 or e10["ndraw"] != 200: raise AnchorError("e: E10 size")
    n = 0
    for key, v in summary.items():
        design, ci, rule, eps = key.split("|")
        if design != "e10" or rule not in ("S3", "B1u_c1s"): continue
        ref = e10["cells"][ci]["library_rules"][f"{rule}|{float(eps)}"]; mine = v["coverage"]["per_realisation"]; refc = ref["coverage_per_realisation"]
        ok = len(mine) == len(refc) and all(abs(a - b) <= 1e-12 for a, b in zip(mine, refc))
        ok = ok and abs(v["cannot_certify"]["mean"] - ref["cannot_certify"]) <= 1e-12 and abs(v["ds_own"]["mean"] - ref["ds_own"]) <= 1e-12
        if not ok: raise AnchorError(("e: E10 values differ from e10.json", ci, rule, eps))
        n += 1
    return f"passed ({n} cell x rule x eps rows of S3 and B1u_c1s equal e10.json within 1e-12)"


def anchor_f(results, simw3_rows_path):
    with open(simw3_rows_path) as fh: stored = json.load(fh)
    KC.require_keys(stored, ("design", "cell", "seed", "draw", "eps", "rule") + CORE, "simw3_rows.json", AnchorError)
    ref = {(r["design"], r["cell"], r["seed"], r["draw"], round(r["eps"], 6)): r for r in stored if r["rule"] == "GEE_c1s"}; n = 0
    for t in results:
        for r in t["rows"]:
            if r["rule"] != "GEE_c1s": continue
            s = ref.get((r["design"], r["cell"], r["seed"], r["draw"], round(r["eps"], 6)))
            if s is None or not all(s[f] == r[f] for f in CORE): raise AnchorError(("f: GEE_c1s row differs from the stored SIMW3 row", r["design"], r["cell"], r["seed"], r["draw"], r["eps"]))
            n += 1
    if n == 0: raise AnchorError("f: no GEE_c1s row compared")
    return n


def summarise(results, EB):
    results = sorted(results, key=lambda t: (t["design"], t["cell"], t["seed"])); by = defaultdict(lambda: defaultdict(list)); exc = defaultdict(Counter); zero = Counter(); nonf = Counter()
    for t in results:
        for r in t["rows"]: by[(t["design"], t["cell"], r["rule"], r["eps"])][t["seed"]].append(r)
        for k, c in t["stats"]["exc"].items(): e, name = k.split("|"); exc[(t["design"], t["cell"], name, float(e))].update(c)
        for k, v in t["stats"]["zero"].items(): e, name = k.split("|"); zero[(t["design"], t["cell"], name, float(e))] += v
        for k, v in t["stats"]["nonfinite"].items(): e, name = k.split("|"); nonf[(t["design"], t["cell"], name, float(e))] += v
    out = {}
    for (design, ci, rule, eps), per in sorted(by.items(), key=lambda kv: (kv[0][0], kv[0][1], ALL_RULES.index(kv[0][2]), -kv[0][3])):
        cell = KC.summarise_cell(per, eps, exc.get((design, ci, rule, eps), Counter()), zero.get((design, ci, rule, eps), 0), nonf.get((design, ci, rule, eps), 0), EB)
        if rule.split("_")[0] in ("PPI", "PPIpp", "DIFFt"): cell["outside_iid_field_sampling"] = bool(design == "e12" and cell_spec(design, ci)["two_stage"] is not None)   # C2 two-stage cells: labelled fields are not a simple random sample of F
        out[f"{design}|{ci}|{rule}|{eps}"] = cell
    return out


def parse_seeds(s):
    lo, hi = (s.split("-") + [s])[:2] if "-" in s else (s, s); seeds = list(range(int(lo), int(hi) + 1))
    if not seeds or min(seeds) < 41 or max(seeds) > 90: raise SystemExit("--seeds must lie in 41..90 (format A-B or A)")
    return seeds


# ------------------------------------------------------------------ v5: 50-realisation run (seeds above 45): columnar rows, sim50 anchor i, orig5 / new45 / all50 blocks
DESIGNS = ("e10", "e12"); CANDS = ("c0", "c1s", "c2s"); ORIG = (41, 42, 43, 44, 45)
COL_KEYS = ("design", "cell", "seed", "draw", "eps", "rule", "cand", "cert", "fpr", "sens", "dse", "dso")        # layout of sim50_rows.npz (sim50_extend.py:89-94 to_cols, :237 savez_compressed), plus lam, zse here
CMETRICS = ("coverage", "cannot_certify", "sens", "ds_eps", "ds_own", "fpr_mean")


def to_cols(rows):
    """Columnar rows (as sim50_extend.to_cols, rule coded by ALL_RULES) plus lam (nan = none) and zse (-1 = none)."""
    f = lambda key, dt: np.array([r[key] for r in rows], dt)
    return dict(design=np.array([DESIGNS.index(r["design"]) for r in rows], np.int8), cell=f("cell", np.int16), seed=f("seed", np.int16), draw=f("draw", np.int16), eps=f("eps", float),
                rule=np.array([ALL_RULES.index(r["rule"]) for r in rows], np.int8), cand=np.array([CANDS.index(r["cand"]) for r in rows], np.int8), cert=f("cert", bool), fpr=f("fpr", float),
                sens=f("sens", float), dse=f("dse", float), dso=f("dso", float), lam=np.array([np.nan if r["lam"] is None else r["lam"] for r in rows], float),
                zse=np.array([-1 if r["zse"] is None else int(r["zse"]) for r in rows], np.int8))


def core_dict(c, names):
    """{(draw, round(eps, 6), rule name): (cert, cand name, fpr, sens, dse, dso)} of the rows of columns c whose rule is in names."""
    idx = np.nonzero(np.isin(c["rule"], [ALL_RULES.index(n) for n in names]))[0]; out = {}
    for i in idx:
        out[(int(c["draw"][i]), round(float(c["eps"][i]), 6), ALL_RULES[int(c["rule"][i])])] = (bool(c["cert"][i]), CANDS[int(c["cand"][i])], float(c["fpr"][i]), float(c["sens"][i]), float(c["dse"][i]), float(c["dso"][i]))
    return out


class Sim50:
    """Stored published sim50 runs (sim50_rows.npz, columns of sim50_extend.to_cols: design, cell, seed, draw, eps, rule, cand, cert, fpr, sens, dse, dso; names in rule_names / cand_names / design_names).
    Only S3 and GEE_c1s rows of seeds >= 46 are kept, grouped by (design, cell, seed)."""
    KEEP = ("S3", "GEE_c1s")

    def __init__(self, dirs, shas):
        self.runs = []
        for d, h in zip(dirs, shas):
            p = Path(d) / "sim50_rows.npz"
            if sha(p) != h: raise AnchorError(("sim50 rows differ from the supplied sha256", str(p)))
            z = np.load(p, allow_pickle=False); KC.require_keys({k: 0 for k in z.files}, COL_KEYS + ("rule_names", "cand_names", "design_names"), f"sim50_rows.npz {p}", AnchorError)
            rn = [str(x) for x in z["rule_names"]]; cn = [str(x) for x in z["cand_names"]]; dn = [str(x) for x in z["design_names"]]
            if any(k not in rn for k in self.KEEP): raise AnchorError(("sim50 rule_names lack S3 / GEE_c1s", rn))
            c = {k: z[k] for k in COL_KEYS}; sel = np.isin(c["rule"], [rn.index(k) for k in self.KEEP]) & (c["seed"] >= 46); c = {k: v[sel] for k, v in c.items()}
            key = (c["design"].astype(np.int64) * 100 + c["cell"]) * 1000 + c["seed"]; o = np.argsort(key, kind="stable"); c = {k: v[o] for k, v in c.items()}; key = key[o]
            u, first = np.unique(key, return_index=True); bounds = list(first) + [len(key)]
            self.runs.append(dict(path=str(p), c=c, rn=rn, cn=cn, dn=dn, groups={int(k): (int(bounds[i]), int(bounds[i + 1])) for i, k in enumerate(u)}))

    def stored(self, design, cell, seed):
        out = []
        for r in self.runs:
            if design not in r["dn"]: continue
            g = r["groups"].get((r["dn"].index(design) * 100 + cell) * 1000 + seed)
            if g is None: continue
            c = r["c"]; d = {}
            for i in range(g[0], g[1]):
                d[(int(c["draw"][i]), round(float(c["eps"][i]), 6), r["rn"][int(c["rule"][i])])] = (bool(c["cert"][i]), r["cn"][int(c["cand"][i])], float(c["fpr"][i]), float(c["sens"][i]), float(c["dse"][i]), float(c["dso"][i]))
            out.append((r["path"], d))
        return out

    def anchor_i(self, design, cell, seed, cols, ndraw):
        """The computed S3 and GEE_c1s key set (rule, draw, eps) of (design, cell, seed) EQUALS the stored key set restricted to draws < ndraw (both directions) and every row equals the stored row exactly, in EVERY stored run that contains the group (runs must also agree with each other).  Returns the number of rows compared (not multiplied by the number of runs)."""
        runs = self.stored(design, cell, seed)
        if not runs: raise AnchorError(("i: no stored sim50 run contains", design, cell, seed))
        mine = core_dict(cols, self.KEEP)
        if len(mine) != 4 * ndraw or any(k[0] >= ndraw for k in mine): raise AnchorError(("i: computed key count is not 2 rules x ndraw x 2 eps", design, cell, seed, len(mine), 4 * ndraw))
        runs = [(p, {k: v for k, v in d.items() if k[0] < ndraw}) for p, d in runs]
        for path, d in runs:
            extra = [k for k in d if k not in mine]
            if extra: raise AnchorError(("i: stored row has no computed counterpart", path, design, cell, seed, extra[0]))
            miss = [k for k in mine if k not in d]
            if miss: raise AnchorError(("i: computed row has no stored counterpart", path, design, cell, seed, miss[0]))
            bad = [k for k in mine if d[k] != mine[k]]
            if bad: raise AnchorError(("i: row differs from the stored sim50 row", path, design, cell, seed, bad[0], mine[bad[0]], d[bad[0]]))
        for (p1, d1), (p2, d2) in zip(runs, runs[1:]):
            common = [k for k in d1 if k in d2]
            if any(d1[k] != d2[k] for k in common): raise AnchorError(("i: stored runs disagree with each other", p1, p2, design, cell, seed))
        return len(mine)


def records_from_cols(c):
    out = {}
    for ri, rule in enumerate(ALL_RULES):
        for eps in EPSS:
            sel = (c["rule"] == ri) & (c["eps"] == eps)
            if not sel.any(): continue
            fpr = c["fpr"][sel]; cert = c["cert"][sel]; lam = c["lam"][sel][cert]
            out[(rule, eps)] = dict(coverage=float(np.mean(fpr <= eps)), cannot_certify=float(1 - np.mean(cert)), sens=float(np.mean(c["sens"][sel])), ds_eps=float(np.mean(c["dse"][sel])),
                                    ds_own=float(np.mean(c["dso"][sel])), fpr_mean=float(np.mean(fpr)), _n=int(sel.sum()), n_cert=int(cert.sum()),
                                    z_cert=int(((c["zse"][sel] == 1) & cert).sum()), lam_sum=float(np.nansum(lam)), lam_n=int((~np.isnan(lam)).sum()))
    return out


def cell_from_records(recs, exc, zero, nonf, EB):
    """One block: same metrics and MCSE definitions as sim50_extend.block / kgppi_common.summarise_cell (MCSE = SD ddof 1 / sqrt(#realisations))."""
    sds = sorted(recs)
    if not sds: return None
    n = int(sum(recs[s]["_n"] for s in sds)); cell = {"n": n, "n_realisations": len(sds), "seeds": [int(s) for s in sds]}
    for mn in CMETRICS:
        v = [recs[s][mn] for s in sds]; cell[mn] = dict(mean=float(np.mean(v)), per_realisation=v, mcse=(float(np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1 else None))
    c = cell["coverage"]["mean"]; cell["coverage"]["mcse_binomial"] = float(np.sqrt(c * (1 - c) / n)); cell["coverage"]["ci90_seedcluster"] = EB.seed_cluster_ci(cell["coverage"]["per_realisation"])
    ex = Counter()
    for s in sds: ex.update(exc.get(s, {}))
    nex = int(sum(ex.values())); lam_n = sum(recs[s]["lam_n"] for s in sds)
    cell.update(n_bound_exceptions=nex, exception_types=[[k, v] for k, v in sorted(ex.items(), key=lambda kv: (-kv[1], kv[0]))[:3]], flag=("exceptions>1%" if nex > KC.EXC_SHARE * n else None),
                n_zero_se_evaluations=int(sum(zero.get(s, 0) for s in sds)), n_nonfinite_ub=int(sum(nonf.get(s, 0) for s in sds)), n_certified=int(sum(recs[s]["n_cert"] for s in sds)),
                n_zero_se_at_certified=int(sum(recs[s]["z_cert"] for s in sds)), mean_lambda_at_certified=(float(sum(recs[s]["lam_sum"] for s in sds) / lam_n) if lam_n else None))
    return cell


def main_npz(a, m, seeds, out):
    """Seeds above 45: tasks = cells x seeds; columnar rows (sim50-style npz); anchors d, f (seeds 41..45 if run), i (seeds 46..90) streamed per task; blocks orig5 / new45 / all50."""
    EB = m["EB"]; cells = parse_cells(a.cells); t0 = time.time(); sim50 = Sim50(a.sim50_dir, a.sim50_sha)
    ref_d = ref_f = None
    if any(s <= 45 for s in seeds):
        with open(a.e12_rows) as fh: sd_ = json.load(fh)
        KC.require_keys(sd_, ("cell", "seed", "draw", "eps", "rule") + CORE, "e12_rows.json", AnchorError)
        ref_d = {(r["cell"], r["seed"], r["draw"], round(r["eps"], 6), r["rule"]): tuple(r[f] for f in CORE) for r in sd_ if r["rule"] in ANCHOR_RULES}; del sd_
        with open(a.simw3_rows) as fh: sf_ = json.load(fh)
        KC.require_keys(sf_, ("design", "cell", "seed", "draw", "eps", "rule") + CORE, "simw3_rows.json", AnchorError)
        ref_f = {(r["design"], r["cell"], r["seed"], r["draw"], round(r["eps"], 6)): tuple(r[f] for f in CORE) for r in sf_ if r["rule"] == "GEE_c1s"}; del sf_
    tasks = [(d, ci, sd, a.ndraw, True) for d, ci in cells for sd in seeds]; done = []; per = defaultdict(dict); exc = defaultdict(lambda: defaultdict(Counter)); zero = defaultdict(lambda: defaultdict(int)); nonf = defaultdict(lambda: defaultdict(int))
    n_i = n_d = n_f = 0; g_i = 0; k3_n = 0; k3_bad = []; probes = []
    with get_context("spawn").Pool(a.workers, initializer=_init, initargs=(a.results_src,)) as pool:
        for i, t in enumerate(pool.imap_unordered(run_task, tasks), 1):
            d, ci, sd, c = t["design"], t["cell"], t["seed"], t["cols"]; print(f"task {i}/{len(tasks)} {d} cell {ci} seed {sd} {t['seconds']:.0f} s", flush=True)
            if sd >= 46: n_i += sim50.anchor_i(d, ci, sd, c, a.ndraw); g_i += 1
            else:
                if d == "e12":
                    for k, v in core_dict(c, ANCHOR_RULES).items():
                        if ref_d.get((ci, sd, k[0], k[1], k[2])) != v: raise AnchorError(("d: E12 row differs from the stored row", ci, sd, k))
                        n_d += 1
                for k, v in core_dict(c, ("GEE_c1s",)).items():
                    if ref_f.get((d, ci, sd, k[0], k[1])) != v: raise AnchorError(("f: GEE_c1s row differs from the stored SIMW3 row", d, ci, sd, k))
                    n_f += 1
            for (rule, eps), rec in records_from_cols(c).items(): per[(d, ci, rule, eps)][sd] = rec
            for kk, cn in t["stats"]["exc"].items(): e, name = kk.split("|"); exc[(d, ci, name, float(e))][sd].update(cn)
            for kk, v in t["stats"]["zero"].items(): e, name = kk.split("|"); zero[(d, ci, name, float(e))][sd] += v
            for kk, v in t["stats"]["nonfinite"].items(): e, name = kk.split("|"); nonf[(d, ci, name, float(e))][sd] += v
            k3_n += t["stats"]["k3_n"]; k3_bad += t["stats"]["k3_bad"]; probes.append(dict(probe=t["probe"], design=d, cell=ci))
            done.append(dict(design=d, cell=ci, seed=sd, cols=c, seconds=t["seconds"]))
    if n_i == 0 or n_i != 4 * a.ndraw * g_i: raise AnchorError(("i: rows compared differ from 2 rules x ndraw x 2 eps x groups (or none compared)", n_i, 4 * a.ndraw * g_i, g_i))
    if k3_bad or k3_n == 0: raise AnchorError(("K3 machinery with b1u at delta/3 differs from S3 rows", k3_bad[:5], k3_n))
    n_a = 0
    if 41 in seeds:
        probs, n_a, _ = KC.check_probe([dict(probe=p["probe"], design=p["design"], cell=p["cell"]) for p in probes], lambda t: (t["design"], t["cell"]), False)
        if probs: raise AnchorError(("PPI-input probe failed", probs[:5]))
    if n_f == 0 and ref_f is not None: raise AnchorError("f: no GEE_c1s row compared")
    probe_a = "not_applicable (seed 41 not run)" if 41 not in seeds else f"passed ({n_a} (cell, draw, eps, grid point) points: sum_F zhat, s2_F(zhat) ddof 1 and labelled zhat equal the brute-force per-field values, rel tol 1e-9; seed 41, first 3 draws, 3 grid points)"
    summary = {}; blk = {}
    for (d, ci, rule, eps), p in sorted(per.items(), key=lambda kv: (kv[0][0], kv[0][1], ALL_RULES.index(kv[0][2]), -kv[0][3])):
        k = (d, ci, rule, eps); sets = dict(orig5=[s for s in p if s in ORIG], new45=[s for s in p if s not in ORIG], all50=list(p))
        cellb = {nm: cell_from_records({s: p[s] for s in ss}, exc[k], zero[k], nonf[k], EB) for nm, ss in sets.items()}
        if rule.split("_")[0] in ("PPI", "PPIpp", "DIFFt"):
            for b in cellb.values():
                if b is not None: b["outside_iid_field_sampling"] = bool(d == "e12" and cell_spec(d, ci)["two_stage"] is not None)
        summary[f"{d}|{ci}|{rule}|{eps}"] = cellb
    e5 = "not_applicable (seeds 41-45 not all run, or ndraw < 200)"
    if all(s in seeds for s in ORIG) and a.ndraw == 200:
        e5 = anchor_e({k: v["orig5"] for k, v in summary.items() if v["orig5"] is not None}, a.e10_json, 5, 200)
    done.sort(key=lambda t: (t["design"], t["cell"], t["seed"])); cols = {k: np.concatenate([t["cols"][k] for t in done]) for k in done[0]["cols"]}
    import io
    buf = io.BytesIO(); np.savez_compressed(buf, rule_names=np.array(ALL_RULES), cand_names=np.array(CANDS), design_names=np.array(DESIGNS), **cols)
    rep = dict(version="kgppi_sim_v5", spec="SPEC_kgppi_v1.md c9f7bbce", script_sha256=sha(__file__), common_sha256=sha(KC.__file__), bounds_sha256=sha(KC.KB.__file__), pins=PINS, file_pins=FILE_PINS,
               simw3_rows=dict(path=a.simw3_rows, sha256=a.simw3_rows_sha256), sim50_runs=[dict(dir=d, sha256=h) for d, h in zip(a.sim50_dir, a.sim50_sha)],
               settings=dict(seeds=seeds, ndraw=a.ndraw, m=M, eps=list(EPSS), delta=KC.DELTA, candidate=CAND, blas_threads=1, blocks=dict(orig5="seeds 41-45", new45="seeds 46-90", all50="all seeds run")),
               anchors=dict(b="passed (make_site2 neutral == make_site bit for bit)", c="passed (replay_kgppi == m3_replay_lib.replay on E10 cell 0, seed 41, 5 draws; S3, B1u_c0, B1u_c1s, GEE_c1s)",
                            d=(f"passed ({n_d} S3 / B1u_c0 / B1u_c1s rows of seeds 41-45 equal the stored E12 rows)" if ref_d is not None else "not_applicable (no seed 41-45)"),
                            e="not_applicable (seeds are not exactly 41-45)", e5=e5,
                            f=(f"passed ({n_f} GEE_c1s rows of seeds 41-45 equal the stored SIMW3 rows exactly)" if ref_f is not None else "not_applicable (no seed 41-45)"), g=probe_a,
                            h=f"passed ({k3_n} draw x eps: K3 machinery with b1u at delta/3 reproduces the S3 rows exactly: cert, cand, fpr, sens, dse, dso)",
                            i=f"passed ({n_i} > 0 S3 and GEE_c1s rows = 2 rules x {a.ndraw} draws x 2 eps x {g_i} (cell, seed) groups of seeds 46-90; computed and stored key sets equal in both directions and rows equal exactly, in every stored run that contains the cell; runs agree with each other)"),
               mcse_definition="SD (ddof 1) of the per-realisation values / sqrt(number of realisations); coverage also: binomial SE sqrt(c(1 - c) / n) over all draws of the block and the seed-cluster 90% interval (" + EB.CI_DEFINITION + ")",
               cells_spec={f"{d}|{ci}": cell_spec(d, ci) for d, ci in cells}, results=summary,
               note="synthetic; no project data; comparison baselines; no rule, constant or baseline definition changed; every cell is reported; rows are in kgppi_sim_rows.npz (columns as sim50_rows.npz, rule coded by rule_names, plus lam and zse)")
    files = {"kgppi_sim_summary.json": json.dumps(rep, indent=1, ensure_ascii=False, allow_nan=False).encode(), "kgppi_sim_rows.npz": buf.getvalue(),
             "run_meta.json": json.dumps(dict(workers=a.workers, seconds=time.time() - t0, task_seconds={f"{t['design']}|{t['cell']}|{t['seed']}": t["seconds"] for t in done}, note="run times only"), indent=1, allow_nan=False).encode()}
    out.mkdir(parents=False, exist_ok=False)
    for n, b in files.items():
        with open(out / n, "xb") as fh: fh.write(b)
    with open(out / "SHA256SUMS", "x") as fh: fh.write("".join(f"{sha(out / n)}  {n}\n" for n in files))
    print(out); return 0


def parse_cells(s):
    if not s: return [(d, ci) for d in ("e10", "e12") for ci in range(N_CELLS[d])]
    out = []
    for part in s.split(";"):
        d, idx = part.split(":"); assert d in N_CELLS, ("unknown design", d)
        for x in idx.split(","):
            ci = int(x); assert 0 <= ci < N_CELLS[d], ("cell out of range", d, ci); out.append((d, ci))
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    ap = argparse.ArgumentParser()
    for k in ("results_src", "e10_json", "e12_rows", "simw3_rows", "simw3_rows_sha256", "out"): ap.add_argument("--" + k, required=True)
    ap.add_argument("--workers", type=int, default=8); ap.add_argument("--cells", default=None); ap.add_argument("--seeds", default="41-45"); ap.add_argument("--ndraw", type=int, default=200)
    ap.add_argument("--sim50_dir", action="append", default=[]); ap.add_argument("--sim50_sha", action="append", default=[])
    a = ap.parse_args(argv); out = Path(a.out)
    KC.gate(argv); m = mods(a.results_src)
    if out.exists() or not OUT_RE.match(out.name) or not out.parent.is_dir(): raise SystemExit("--out must be a new directory kgppi_sim_<UTC yyyymmddThhmmssZ> in an existing parent")
    seeds = parse_seeds(a.seeds)
    if not (1 <= a.workers <= MAX_WORKERS) or not (1 <= a.ndraw <= 200): raise SystemExit("workers 1..16, ndraw 1..200")
    npz = max(seeds) > 45
    if npz and (not a.sim50_dir or len(a.sim50_dir) != len(a.sim50_sha)): raise SystemExit("seeds above 45 need --sim50_dir and --sim50_sha, given the same number of times")
    # all anchors that need no run, before anything is computed
    check_pins()
    for k, p in (("e10_json", a.e10_json), ("e12_rows", a.e12_rows)):
        if sha(p) != FILE_PINS[k]: raise AnchorError(("input file differs from its pin", k))
    if sha(a.simw3_rows) != a.simw3_rows_sha256: raise AnchorError(("stored SIMW3 rows differ from the supplied sha256", a.simw3_rows))
    anchor_b(); n_c = anchor_c()
    if npz: return main_npz(a, m, seeds, out)
    tasks = [(d, ci, sd, a.ndraw, False) for d, ci in parse_cells(a.cells) for sd in seeds]; t0 = time.time()
    with get_context("spawn").Pool(a.workers, initializer=_init, initargs=(a.results_src,)) as pool:
        results = []
        for i, res in enumerate(pool.imap_unordered(run_task, tasks), 1):
            results.append(res); print(f"task {i}/{len(tasks)} {res['design']} cell {res['cell']} seed {res['seed']} {res['seconds']:.0f} s", flush=True)
    probs3, n_k3 = KC.check_k3(results)
    if probs3: raise AnchorError(("K3 machinery with b1u at delta/3 differs from S3 rows", probs3))
    probs, n_a, _ = KC.check_probe(results, lambda t: (t["design"], t["cell"]), False) if 41 in seeds else ([], 0, 0)
    if probs: raise AnchorError(("PPI-input probe failed", probs[:5]))
    probe_a = ("not_applicable (seed 41 not run)" if 41 not in seeds else "") or f"passed ({n_a} (cell, draw, eps, grid point) points: sum_F zhat, s2_F(zhat) ddof 1 and labelled zhat equal the brute-force per-field values, rel tol 1e-9; seed 41, first 3 draws, 3 grid points)"
    n_d = anchor_d(results, a.e12_rows); summary = summarise(results, m["EB"]); e_txt = anchor_e(summary, a.e10_json, 5 if seeds == list(range(41, 46)) else 0, a.ndraw); n_f = anchor_f(results, a.simw3_rows)
    cells = {f"{d}|{ci}": cell_spec(d, ci) for d, ci in parse_cells(a.cells)}
    rep = dict(version="kgppi_sim_v5", spec="SPEC_kgppi_v1.md c9f7bbce", script_sha256=sha(__file__), common_sha256=sha(KC.__file__), bounds_sha256=sha(KC.KB.__file__), pins=PINS, file_pins=FILE_PINS,
               simw3_rows=dict(path=a.simw3_rows, sha256=a.simw3_rows_sha256),
               settings=dict(seeds=seeds, ndraw=a.ndraw, m=M, eps=list(EPSS), delta=KC.DELTA, candidate=CAND, blas_threads=1),
               anchors=dict(b="passed (make_site2 neutral == make_site bit for bit)", c=f"passed (replay_kgppi == m3_replay_lib.replay, {n_c} rows: S3, B1u_c0, B1u_c1s, GEE_c1s)",
                            d=f"passed ({n_d} S3 / B1u_c0 / B1u_c1s rows equal the stored E12 rows)", e=e_txt, f=f"passed ({n_f} GEE_c1s rows equal the stored SIMW3 rows exactly)", g=probe_a, h=f"passed ({n_k3} draw x eps: K3 machinery with b1u at delta/3 reproduces the S3 rows exactly: cert, cand, fpr, sens, dse, dso)"),
               mcse_definition="SD (ddof 1) of the per-realisation values / sqrt(number of realisations); coverage also: binomial SE sqrt(c(1 - c) / n) over all draws and the seed-cluster 90% interval (" + m["EB"].CI_DEFINITION + ")",
               cells_spec=cells, results=summary,
               note="synthetic; no project data; comparison baselines; no rule, constant or baseline definition changed; every cell is reported; zero-SE and non-finite cases counted, not patched; outside_iid_field_sampling = true marks the four two-stage (C2) cells for the PPI-family rules, whose iid-field assumption does not hold there")
    rows = [r for t in sorted(results, key=lambda t: (t["design"], t["cell"], t["seed"])) for r in t["rows"]]
    files = {"kgppi_sim_summary.json": json.dumps(rep, indent=1, ensure_ascii=False, allow_nan=False), "kgppi_sim_rows.json": json.dumps(rows, allow_nan=False),
             "run_meta.json": json.dumps(dict(workers=a.workers, seconds=time.time() - t0, task_seconds={f"{t['design']}|{t['cell']}|{t['seed']}": t["seconds"] for t in results}, note="run times only; kept out of the summary so that kgppi_sim_summary.json and rows are reproducible"), indent=1, allow_nan=False)}
    out.mkdir(parents=False, exist_ok=False)
    for n, txt in files.items():
        with open(out / n, "x") as fh: fh.write(txt)
    with open(out / "SHA256SUMS", "x") as fh: fh.write("".join(f"{sha(out / n)}  {n}\n" for n in files))
    print(out); return 0


if __name__ == "__main__":
    try: sys.exit(main())
    except (AnchorError, AssertionError) as e: print("ANCHOR MISMATCH (exit 3, nothing written):", e, file=sys.stderr); sys.exit(3)
