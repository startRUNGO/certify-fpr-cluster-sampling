# P5a extra baselines, run R1 (SPEC_kgppi_v1.md, sha256 prefix c9f7bbce): KGdf / KG0 (Korn-Graubard) and field-level PPI / PPI++ on the 4 development sites of the SPLIT dev evaluation
#   (bbbc041_all, mpidb_full, lacuna_B, old MP-IDB), 5 seeds x 200 draws, both eps, candidates c1s (main, as Table 3) and c0 (record), exactly the REV-1 draws.  LOCAL, read-only.  WRITTEN, NOT RUN, until 实验管理 approves.
# NATURE: comparison baselines only.  No confirmation site (PlasmoCount, IML, M5, Sudan, NIH test, NIH validation) is read.  No rule, constant, grid, stream or baseline definition is changed; nothing is selected from these results;
#   every cell is reported.  Bound formulas: kgppi_bounds.py (header).  Draw loop: kgppi_common.replay_kgppi (copy of m3_replay_lib.replay with the field identities handed to the rules; as m3_split_dev_eval.run_site_seed).
# Rules (per grid point, REV-1 fixed-sequence test on the S3 grid, L.fixed_sequence): KGdf_c1s, KGdf_c0, KG0_c1s, KG0_c0, PPI_c1s, PPI_c0, PPIpp_c1s, PPIpp_c0 (published PPI / PPI++, normal quantile, no fpc), DIFFt_c1s, DIFFt_c0 (finite-population difference estimator, t quantile; = v1 "PPI"); GEE_c1s (anchor + reference); S3, B1u_c0, B1u_c1s (anchor + reference).
#   Bound exceptions are counted per (site, eps, rule) and type and re-raised (not certified); a cell with exceptions > 1% of its draws is flagged.  PPI zero-SE evaluations are counted (zero_se), not patched.
# PPI inputs: for every site field F (unlabelled): c_f, g_f(tau) via m3_k12_dev_eval.AllCells (sum_F zhat = AllCells.w_stats(t, eps)[0]; population sd -> s2_F ddof 1), labelled fields: AllCells.c_lab / g_lab.
# Anchors (exit 3, nothing written): (1) sha256 of every imported module equals its pin (a pin of "TO_FILL" = refuse to run); (2) sha256 of the stored W3 JSON equals --w3_json_sha256; (3) the 7 input pins of m3_replay_lib.PIN and the
#   old MP-IDB files (m3_stress.StressInputs); (4) replay self-check of this loop, S3 / B1u_c0 / B1u_c1s vs stored REV-1, 4 sites, 1e-12 (m3_stress.check, as m3_split_dev_eval); (5) GEE_c1s of this loop equals the stored W3
#   GEE_c1s cell values (coverage, cannot_certify, sens, ds_eps, ds_own, n) on the 3 W3 sites bbbc041_all, mpidb_full, lacuna_B within 1e-12, both eps.
# Output per (site, rule, eps): n, coverage, cannot_certify, sens, ds_eps, ds_own, fpr_mean (each mean, per-seed values, MC SE), coverage binomial SE and 90% seed-cluster interval (ebatch_lib.seed_cluster_ci), exceptions, flag,
#   n_zero_se_evaluations, n_zero_se_at_certified, mean_lambda_at_certified (PPIpp).  New directory kgppi_dev_<UTC yyyymmddThhmmssZ> with kgppi_dev_summary.json, kgppi_dev_rows.json (per draw, without ni / fields), SHA256SUMS;
#   'x' mode, allow_nan=False.  Prints the directory only.
# Usage: python3 -I -B kgppi_dev_eval.py --results_src <repo>/code/results_src --a2link .. --ids_iter1 .. --mhlh .. --rev1_bbbc .. --rev1_mh .. --rev1_lh .. --mh_rev1_py .. --old_s41 .. --old_dir ..
#        --w3_json <W3 output json> --w3_json_sha256 <hex> --out <parent>/kgppi_dev_<UTC> [--workers 8]
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[_k] = "1"
import argparse, hashlib, json, re, sys, time
from collections import Counter, defaultdict
from multiprocessing import get_context
from pathlib import Path
from types import SimpleNamespace
import numpy as np

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import kgppi_common as KC   # noqa: E402

# Pins of the imported modules.  Values copied from simw3_baselines.py / e12_stress.py; m3_k12_dev_eval and m3_stress filled by 实验管理 (v2); a "TO_FILL" value would make the script refuse to run.
PINS = {"m3_replay_lib": "ed9d1f17701c9f30e92df0152a1c10bec6f7ee2d2bc392e65d617962ff0081de", "m3_w3_baselines": "249be3977f9c7e06dbcaea0830baef92a0fb65b7430d7c802a457cb0c809c20e",
        "ebatch_lib": "359b6bce2dfdbf50a2acb8b909d631ab40d445447275915e2318e70981ef007f", "m3_k12_dev_eval": "0091a3337074a227e404f0585966b87a9f5e9e55cfbb8dd766df7e4618893b67", "m3_stress": "75eb9afd3a130b00170757c4027f8b158bf95deb0ad6124229e9292c60e2d1ad"}
OLD = "mpidb_old"; REBUILT = ("bbbc041_all", "mpidb_full", "lacuna_B"); SITES = REBUILT + (OLD,); EPSS = (0.10, 0.05); M = 22
RULES = KC.rules_for(("c1s", "c0")); BASE_RULES = ("S3", "B1u_c0", "B1u_c1s"); ALL_RULES = list(BASE_RULES) + [r[0] for r in RULES] + [r[0] for r in KC.K3_RULES]
OUT_RE = re.compile(r"^kgppi_dev_\d{8}T\d{6}Z$"); MAX_WORKERS = 16
INPUT_KEYS = ("a2link", "ids_iter1", "mhlh", "rev1_bbbc", "rev1_mh", "rev1_lh", "mh_rev1_py", "old_s41", "old_dir")
_G = {}


class AnchorError(Exception): pass


def sha(p):
    if not Path(p).is_file(): return None
    with open(p, "rb") as fh: return hashlib.sha256(fh.read()).hexdigest()


def mods(results_src):
    """Imports once per process (parent and workers)."""
    if not _G.get("mods"):
        R = Path(results_src)
        sys.path[:0] = [str(R / "e_batch"), str(R / "m3" / "stress"), str(R / "m3" / "k2prep")]
        import m3_replay_lib as L, m3_k12_dev_eval as E, m3_stress as ST, m3_w3_baselines as W3, ebatch_lib as EB
        for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ[_k] = "1"
        if W3.L is not L or ST.L is not L or E.L is not L: raise AnchorError("modules did not import the same m3_replay_lib")
        _G["mods"] = dict(L=L, E=E, ST=ST, W3=W3, EB=EB)
    return _G["mods"]


def check_pins(m):
    files = {"m3_replay_lib": m["L"], "m3_w3_baselines": m["W3"], "ebatch_lib": m["EB"], "m3_k12_dev_eval": m["E"], "m3_stress": m["ST"]}
    unfilled = [n for n in files if PINS[n] == "TO_FILL"]
    if unfilled: raise AnchorError(("pin not filled (TO_FILL), refusing to run", unfilled))
    bad = [n for n, mod in files.items() if sha(mod.__file__) != PINS[n]]
    if bad: raise AnchorError(("module differs from its pin", bad))


def setup_old(m):
    L = m["L"]; L.SITECFG[OLD] = (8, 1); L.M = M
    if OLD not in L.DEV: L.DEV = tuple(L.DEV) + (OLD,)


def make_inputs(m, cfg): return m["ST"].StressInputs(SimpleNamespace(**cfg))


def _init(results_src, cfg):
    m = mods(results_src); setup_old(m); _G["inp"] = make_inputs(m, cfg)


def run_task(args):
    site, sd = args; m = _G["mods"]; L = m["L"]; t0 = time.time(); stats = KC.Stats()
    probe = dict(do_b=True, n_a=0, n_b=0, bad=[]) if sd == 41 else None
    rows = KC.replay_kgppi(L, m["E"].AllCells, m["W3"], _G["inp"], sd, site, KC.uniform_sampler, RULES, stats, probe=probe, E=m["E"], k3=KC.K3_RULES)
    if probe is not None: probe.pop("cells", None)
    return dict(site=site, seed=sd, rows=rows, stats=stats.dump(), probe=probe, used=dict(_G["inp"].used), seconds=time.time() - t0)


def anchor_w3(summary, w3_json_path):
    with open(w3_json_path) as fh: w3 = json.load(fh)
    KC.require_keys(w3, ("cells",), "W3 json", AnchorError); KC.require_keys(w3["cells"], ("site", "eps", "rule", "coverage", "cannot_certify", "sens", "ds_eps", "ds_own", "n"), "W3 json cells[0]", AnchorError)
    n = 0
    for site in REBUILT:
        for eps in EPSS:
            ref = [c for c in w3["cells"] if c["site"] == site and abs(c["eps"] - eps) < 1e-12 and c["rule"] == "GEE_c1s"]
            if len(ref) != 1: raise AnchorError(("W3 json: GEE_c1s cell not found exactly once", site, eps, len(ref)))
            ref = ref[0]; mine = summary[f"{site}|GEE_c1s|{eps}"]
            pairs = [("coverage", mine["coverage"]["mean"], ref["coverage"]), ("cannot_certify", mine["cannot_certify"]["mean"], ref["cannot_certify"]), ("sens", mine["sens"]["mean"], ref["sens"]),
                     ("ds_eps", mine["ds_eps"]["mean"], ref["ds_eps"]), ("ds_own", mine["ds_own"]["mean"], ref["ds_own"]), ("n", float(mine["n"]), float(ref["n"]))]
            bad = [(k, a, b) for k, a, b in pairs if abs(a - b) > 1e-12]
            if bad: raise AnchorError(("GEE_c1s differs from the stored W3 cell", site, eps, bad))
            n += 1
    return f"passed (GEE_c1s equals the stored W3 values within 1e-12 on {n} site x eps cells; coverage, cannot_certify, sens, ds_eps, ds_own, n)"


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    ap = argparse.ArgumentParser(); ap.add_argument("--results_src", required=True)
    for k in INPUT_KEYS + ("w3_json", "w3_json_sha256", "out"): ap.add_argument("--" + k, required=True)
    ap.add_argument("--workers", type=int, default=8); a = ap.parse_args(argv); out = Path(a.out)
    KC.gate(argv)
    if out.exists() or not OUT_RE.match(out.name) or not out.parent.is_dir(): raise SystemExit("--out must be a new directory kgppi_dev_<UTC yyyymmddThhmmssZ> in an existing parent")
    if not (1 <= a.workers <= MAX_WORKERS): raise SystemExit("workers 1..16")
    m = mods(a.results_src); L, ST, EB = m["L"], m["ST"], m["EB"]
    check_pins(m)
    if sha(a.w3_json) != a.w3_json_sha256: raise AnchorError(("stored W3 json differs from the supplied sha256", a.w3_json))
    cfg = {k: getattr(a, k) for k in INPUT_KEYS}; setup_old(m); inp = make_inputs(m, cfg)      # pins of the 7 inputs + old MP-IDB files checked here
    if sorted(inp.old) != [41, 42, 43, 44, 45]: raise AnchorError("old MP-IDB needs all 5 seeds")
    tasks = [(s, sd) for s in SITES for sd in L.SEEDS]; t0 = time.time(); results = []
    with get_context("spawn").Pool(a.workers, initializer=_init, initargs=(a.results_src, cfg)) as pool:
        for i, res in enumerate(pool.imap_unordered(run_task, tasks), 1):
            results.append(res); print(f"task {i}/{len(tasks)} {res['site']} seed {res['seed']} {res['seconds']:.0f} s", flush=True)
    results.sort(key=lambda t: (SITES.index(t["site"]), t["seed"])); rows = [r for t in results for r in t["rows"]]
    for t in results: inp.used.update(t["used"])
    # anchor 4: REV-1 replay self-check of this loop (same check as m3_split_dev_eval)
    status, bad_ = ST.check(inp, rows, SITES, M)
    if bad_ or not all(v.startswith("self-check passed") for v in status.values()): raise AnchorError(("replay self-check failed or not possible", bad_[:5], status))
    # anchors 6 and 7 (v3, real data, read-only): PPI inputs by brute force from the per-field cells, and DIFFt at delta/3 == m3_k12_dev_eval.k1_ub(..., "t")
    probs3, n_k3 = KC.check_k3(results)
    if probs3: raise AnchorError(("K3 machinery with b1u at delta/3 differs from S3 rows", probs3))
    probs, n_a, n_b = KC.check_probe(results, lambda t: t["site"], True)
    if probs: raise AnchorError(("PPI-input / DIFFt probe failed", probs[:5]))
    probe_a = f"passed ({n_a} (site, draw, candidate, eps, grid point) points: sum_F zhat, s2_F(zhat) ddof 1 and labelled zhat equal the brute-force per-field values, rel tol 1e-9; seed 41, first 3 draws, 3 grid points)"
    probe_b = f"passed ({n_b} points: DIFFt at alpha = delta/3 equals m3_k12_dev_eval.k1_ub t-variant, rel tol 1e-12, where sd(e) > degenerate_tol)"
    # summaries
    by =defaultdict(lambda: defaultdict(list)); exc = defaultdict(Counter); zero = Counter(); nonf = Counter()
    for r in rows: by[(r["site"], r["rule"], r["eps"])][r["seed"]].append(r)
    for t in results:
        for k, c in t["stats"]["exc"].items(): e, name = k.split("|"); exc[(t["site"], float(e), name)].update(c)
        for k, v in t["stats"]["zero"].items(): e, name = k.split("|"); zero[(t["site"], float(e), name)] += v
        for k, v in t["stats"]["nonfinite"].items(): e, name = k.split("|"); nonf[(t["site"], float(e), name)] += v
    summary = {}
    for s in SITES:
        for rule in ALL_RULES:
            for eps in EPSS: summary[f"{s}|{rule}|{eps}"] = KC.summarise_cell(by[(s, rule, eps)], eps, exc.get((s, eps, rule), Counter()), zero.get((s, eps, rule), 0), nonf.get((s, eps, rule), 0), EB)
    w3_txt = anchor_w3(summary, a.w3_json)                                                             # anchor 5
    rep = dict(version="kgppi_dev_v4", spec="SPEC_kgppi_v1.md c9f7bbce", script_sha256=sha(__file__), common_sha256=sha(KC.__file__), bounds_sha256=sha(KC.KB.__file__), pins=PINS,
               inputs_sha256=dict(L.PIN), score_files_sha256=inp.used, w3_json=dict(path=a.w3_json, sha256=a.w3_json_sha256),
               nature="comparison baselines on development sites; no selection; every cell reported; not confirmatory evidence",
               settings=dict(delta=KC.DELTA, eps=list(EPSS), m=M, seeds=list(L.SEEDS), ndraw=L.NDRAW, candidates=["c1s", "c0"], blas_threads=1, sites=list(SITES)),
               anchors=dict(replay_self_check=status, gee_vs_w3=w3_txt, ppi_inputs_bruteforce=probe_a, diff_vs_k1t=probe_b, k3_b1u_vs_s3=f"passed ({n_k3} draw x eps: K3 machinery with b1u at delta/3 reproduces the S3 rows exactly: cert, cand, fpr, sens, dse, dso)"), results=summary,
               note="KGdf = Korn-Graubard df-adjusted, KG0 = without df factor, PPI = published PPI (lambda 1, normal quantile, no fpc), PPIpp = published PPI++ (lambda_hat plug-in with s2_F), DIFFt = finite-population difference estimator (t quantile); PPI family certifies iff UB_T <= 0; zero-SE and non-finite cases counted, not patched")
    files = {"kgppi_dev_summary.json": json.dumps(rep, indent=1, ensure_ascii=False, allow_nan=False),
             "kgppi_dev_rows.json": json.dumps(rows, allow_nan=False),
             "run_meta.json": json.dumps(dict(workers=a.workers, seconds=time.time() - t0, task_seconds={f"{t['site']}|{t['seed']}": t["seconds"] for t in results}, note="run times only; kept out of the summary so that kgppi_dev_summary.json and rows are reproducible"), indent=1, allow_nan=False)}
    out.mkdir(parents=False, exist_ok=False)
    for n, txt in files.items():
        with open(out / n, "x") as fh: fh.write(txt)
    with open(out / "SHA256SUMS", "x") as fh: fh.write("".join(f"{sha(out / n)}  {n}\n" for n in files))
    print(out); return 0


if __name__ == "__main__":
    try: sys.exit(main())
    except (AnchorError, AssertionError) as e: print("ANCHOR MISMATCH (exit 3, nothing written):", e, file=sys.stderr); sys.exit(3)
