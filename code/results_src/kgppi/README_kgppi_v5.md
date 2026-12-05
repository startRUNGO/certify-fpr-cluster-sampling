# P5a KG / PPI / PPI++ / DIFFt baselines: scripts v5 (spec SPEC_kgppi_v1.md c9f7bbce + 实验管理 decisions)

STATUS: written, not run, not reviewed. Nothing here has been executed. 实验管理 reviews, then runs on the VM.
Scope: comparison baselines only. Development sites (R1) and synthetic designs (R2). No confirmation site is read. No existing rule, constant, grid, stream or baseline is changed.
(`scripts_v1/` and `scripts_v2/` are untouched. `README_kgppi_v1.md` and `README_kgppi_v2.md` in this folder are only pointers to this file.)

## Five bound families (rule names with suffix `_c1s` / `_c0` in R1, `_c1s` in R2)
| rule | definition |
|---|---|
| `KGdf_` | Korn-Graubard df-adjusted design-effect Clopper-Pearson (as v1) |
| `KG0_` | same without the df factor (as v1) |
| `PPI_` | published PPI mean CI (Angelopoulos et al. 2023), fields as iid units: T_hat = sum_F zhat + F mean_m(e); Var = F^2 [ s2_F(zhat)/F + s2_m(e)/m ] (ddof 1, no finite-population factor); UB_T = T_hat + z_{1-delta} SE (normal quantile) |
| `PPIpp_` | published PPI++ (Angelopoulos, Duchi, Zrnic 2023): lambda = Cov_m(z, zhat) / ((1 + m/F) s2_F(zhat)) clipped to [0,1] (1 if s2_F(zhat) = 0); T_hat = lambda sum_F zhat + F mean_m(z - lambda zhat); Var = F^2 [ lambda^2 s2_F/F + s2_m(z - lambda zhat)/m ]; normal quantile. lambda forced to 1 equals PPI exactly |
| `DIFFt_` | the v1 "PPI": finite-population difference estimator, sum_F zhat treated as known, SE = F sd(e)/sqrt(m) sqrt(1 - m/F), t_{m-1} quantile |

Certify iff UB_T <= 0 (PPI family) or UB <= eps (KG). Reference rows in the same output: `S3 B1u_c0 B1u_c1s GEE_c1s`.
DIFFt and PPI differ in exactly three places: the finite-population factor (1 - m/F), the s2_F(zhat)/F variance term, the quantile (t_{m-1} vs normal).

## Files
| file | role |
|---|---|
| `kgppi_bounds.py` | pure functions (numpy / scipy): `kg_ub`, `kg_detail`, `kg_from_V`, `ppi_ub_T`, `ppipp_ub_T`, `diff_ub_T` (+ `_summary` variants). Formulas in the header. |
| `kgppi_common.py` | EXTRA file: `replay_kgppi` (copy of `m3_replay_lib.replay` with sampler hook, drawn field identities handed to the rules), `summarise_cell`, `require_keys` (anchor-file layout check). |
| `kgppi_dev_eval.py` | run R1: 4 development sites, 5 seeds x 200 draws, both eps, c1s and c0. |
| `kgppi_sim_eval.py` | run R2: SIMW3 framework, E10 (10 cells) + E12 (24 cells), c1s only. |
| `test_kgppi_bounds.py` | unit tests (spec list + hand-computed 3-field examples; hand computations in the comments). |

PPI quantities are taken from existing code: `m3_k12_dev_eval.AllCells` (`c_lab` line 69, `g_lab` line 66, `w_stats` line 61), exactly as `m3_split_dev_eval.run_site_seed` (line 132) and `m3_k12_dev_eval.run_site_seed` (line 154). Only conversion: s2_F(zhat) ddof 1 = (population sd from `w_stats`)^2 F/(F-1). zhat counts all cells (label-free), confirmed.

## Usage (placeholders)
Unit tests: `cd <scripts_v5> && python3 -B test_kgppi_bounds.py` (optional: `KGPPI_RESULTS_SRC=<repo>/code/results_src` adds the check that the KG variance equals the sandwich V of `gee_ub`).

R1:
```
python3 -I -B kgppi_dev_eval.py --results_src <repo>/code/results_src \
  --a2link <a2_link dir> --ids_iter1 <ids_iter1.npz> --mhlh <mhlh dir> \
  --rev1_bbbc <rev1_results bbbc json> --rev1_mh <mh rev1 json> --rev1_lh <lh rev1 json> --mh_rev1_py <mh_rev1.py> \
  --old_s41 <iter1 a2_s41_scores.npz> --old_dir <runs/a2_iter1_mpidb_old_<UTC>> \
  --w3_json <stored W3 output json> --w3_json_sha256 <sha256 of that json> \
  --out <existing parent>/kgppi_dev_<UTC yyyymmddThhmmssZ> [--workers 8]
```
R2:
```
python3 -I -B kgppi_sim_eval.py --results_src <repo>/code/results_src \
  --e10_json <ebatch_e10.json> --e12_rows <out_e12/e12_rows.json> \
  --simw3_rows <simw3_<UTC>/simw3_rows.json> --simw3_rows_sha256 <sha256 of that file> \
  --out <existing parent>/kgppi_sim_<UTC yyyymmddThhmmssZ> [--workers 8] [--cells e10:0,3;e12:19] [--seeds 41-45] [--ndraw 200]
```
UTC stamp from `date -u +%Y%m%dT%H%M%SZ`. Thread caps OMP / MKL / OPENBLAS = 1; `--workers` default 8, maximum 16. Pilot suggestion for R2: `--cells e10:0 --seeds 41-41 --ndraw 20` (anchor e is then skipped as non-default size).

## Outputs
New directory (x mode, allow_nan=False): `kgppi_dev_summary.json` + `kgppi_dev_rows.json` + `run_meta.json` + `SHA256SUMS` (R1); `kgppi_sim_summary.json` + `kgppi_sim_rows.json` + `run_meta.json` + `SHA256SUMS` (R2). Prints the directory.
Per (site or cell, rule, eps): n, coverage, cannot_certify, sens, ds_eps, ds_own, fpr_mean (mean, per-seed values, MC SE), coverage binomial SE and 90% seed-cluster interval, `n_bound_exceptions`, `exception_types`, `flag` ("exceptions>1%"), `n_zero_se_evaluations`, `n_zero_se_at_certified`, `mean_lambda_at_certified` (PPIpp only).
Exit 3 = anchor failure (nothing written); exit 4 = confirmatory-site string in an argument.

## Anchors
R1: module pins; sha of the stored W3 JSON (argument); `m3_replay_lib.PIN` input pins and old MP-IDB manifests (`StressInputs`); replay self-check S3 / B1u_c0 / B1u_c1s vs stored REV-1 on 4 sites (1e-12, `m3_stress.check`); GEE_c1s equals stored W3 GEE_c1s on the 3 W3 sites, both eps (coverage, cannot_certify, sens, ds_eps, ds_own, n; 1e-12).
R2: module pins; file pins of e10 json / e12 rows; stored SIMW3 rows sha (argument); anchors b, c, d, e of `simw3_baselines` (c against `kgppi_common.replay_kgppi`, incl. GEE_c1s); extra anchor f: GEE_c1s rows equal the stored SIMW3 GEE_c1s rows exactly.
Layout checks (v2, Q8): before each anchor file is used, `require_keys` prints the top-level keys (or the keys of the first element of a list) to stderr and exits 3 with a clear message if an expected key is missing. Expected: W3 json `cells[]` with site, eps, rule, coverage, cannot_certify, sens, ds_eps, ds_own, n; e12_rows and simw3_rows: lists of rows with (design,) cell, seed, draw, eps, rule, cert, cand, fpr, sens, dse, dso; e10 json: reps, ndraw, cells["0"].library_rules["S3|0.1"] with coverage_per_realisation, cannot_certify, ds_own.

## Pins
Filled (v2, 实验管理): `m3_k12_dev_eval` 0091a333...3b67, `m3_stress` 75eb9afd...1ad. Copied from `simw3_baselines.py`: `m3_replay_lib`, `m3_w3_baselines`, `e10_synth` (00be97b1..., the ORIGINAL file on the VM; the public repo copy is the redacted e6a0b001..., so do not run these scripts against the public copy), `e12_stress`, `ebatch_lib`, FILE_PINS. No `TO_FILL` remains. Argument-supplied: `--w3_json_sha256` (R1), `--simw3_rows_sha256` (R2). The shas of `kgppi_bounds.py`, `kgppi_common.py` and the scripts are recorded in the output, not pinned; 实验管理 records them at review.

## Expected runtime and memory (estimates, not measured; closed-form bounds, no bootstrap)
- R1: 20 tasks (4 sites x 5 seeds). Per task: population build + AllCells for c0 and c1s, then 200 draws x 2 eps x 10 extra rules x about a dozen grid points, plus the S3 / B1u replay as in REV-1. Rough guess 1-3 min per task, 0.3-1 CPU hour in total, about 10 min wall at 8 workers; about 1-3 GB per worker, about 1 GB in the parent; disk about 75 MB rows + 1 MB summary.
- R2: 170 tasks (34 cells x 5 realisations), each one synthetic site. Rough guess 20-60 s per task, 1-3 CPU hours, 10-25 min wall at 8 workers; about 0.3 GB per worker, 2-3 GB in the parent (stored E12 and SIMW3 rows), about 5-6 GB total at 8 workers; disk about 70 MB rows.
A pilot should replace these guesses.

## Decisions and remaining assumptions
Decided by 实验管理: Q1 (five families as above), Q2 (zhat counts all cells), Q3-Q6 accepted, Q7 (keep pin 00be97b1), Q8 (layout check with clear exit 3).
Still as implemented (accepted): zero_se for PPI / PPIpp is flagged on the labelled residual (sd <= 1e-9 max(1, max|v|); SE never patched, and for PPI / PPIpp SE can stay > 0 through the s2_F term); the same tolerance on the sd scale decides s2_F(zhat) = 0 (lambda = 1); KG cap only in the branch 0 < p_hat < 1, V > 0, N < 2 or m < 2 raises ValueError (counted exception); NaN or infinite UB_T = not certified, uncounted; s2_F uses all F site fields with >= 1 negative (AllCells.F), labelled fields included.
New small note: the published plug-in lambda uses s2_F(zhat) over all F fields (not the labelled variance as in v1), as instructed.

## Changes v2 -> v3 (after the Sonnet review, REVIEW_v2_sonnet.md)
1. Real-data anchors before anything is written (AnchorError, exit 3). Read-only, no random numbers, seed 41, first 3 draws of every site (R1) / cell (R2), 3 grid points (first, middle, last) per candidate and both eps:
   (a) R1 and R2: sum_F zhat_f and s2_F(zhat) (ddof 1) recomputed by brute force from the per-field cells (`pop["sc"][k]`, `pop["g"]`, loop over the F site fields) equal the w_stats-derived values used by the PPI path (relative tol 1e-9); the labelled zhat_i equal the brute-force per-field values; every site / cell must have been probed (n > 0).
   (b) R1 only: DIFFt at alpha = delta/3 equals the existing t-variant `m3_k12_dev_eval.k1_ub(e, Sw, F, m, None, "t", key)` (relative tol 1e-12) wherever sd(e) > `degenerate_tol(e)` (k1_ub returns +inf below the tolerance, DIFFt does not, so those points are skipped).
2. `n_nonfinite_ub` per cell: evaluations whose bound was NaN or infinite (still not certified). Should be 0.
3. AssertionError (pin checks in `m3_replay_lib.Inputs` / `StressInputs`, library asserts) now exits 3 too.
4. Version strings `kgppi_dev_v3` / `kgppi_sim_v3`; notes describe the five families; stale test-header path fixed; dead `compact()` removed.
5. Reproducible summary: run times and worker count are in `run_meta.json` (not in the summary); `exception_types` sorted by (-count, name); R2 summarises results in sorted order. The summary and rows files are then byte-identical between identical runs (run_meta.json is not).
6. Confirmatory-site filter matches whole words only (`kgppi_common.forbidden_arg`): a word is `iml`, `m5`, `r8`, or starts with `plasmo` / `sudan`; `.../simlink/...` passes. Used by both scripts (R2 no longer calls `e12_stress.gate`; module check kept). `m3_replay_lib.Inputs` still has its own substring assertion on `iml` / `plasmo` (library, unchanged); it now exits 3 via item 3.
7. R2 summary: PPI / PPIpp / DIFFt cells carry `outside_iid_field_sampling` (true for the four two-stage C2 cells, false elsewhere). In those cells the labelled fields are not a simple random sample of F and sum_F zhat runs over slides that cannot be drawn; read any PPI-family undercoverage there as outside the design assumptions, not as a bug.
New unit test: `TestGate` (whole-word filter).
Operational (not in the scripts): apply `nice`, the MemAvailable gate and the one-job check at launch; set `KGPPI_RESULTS_SRC` when running the tests so the KG-variance test is not skipped.

## v4: fair multi-candidate (K3) versions of the PPI family
New rules in R1 and R2 (extra keys; all v3 rules and anchors unchanged): `PPI_K3`, `PPIpp_K3`, `DIFFt_K3`.
For each candidate k in (c0, c1s, c2s): the same bound as `PPI_` / `PPIpp_` / `DIFFt_` at alpha = delta/3 with the REV-1 fixed-sequence test on that candidate's own grid (as S3 does per candidate); then the S3 combination: union over candidates, among certified candidates the one with the largest share of labelled positives (all 22 fields) above its certified threshold, ties c0 > c1s > c2s; none certified: fallback = largest grid threshold of c0, scored as cannot_certify (cand c0, cert false).
The S3 combination is NOT re-implemented: it is `m3_replay_lib.replay` lines 136-142 (library; the library hard-codes B1u at delta/3 inside S3). The copy in `kgppi_common.replay_kgppi` had carried those lines since v1; v4 factors them into `kgppi_common.choose_union` and the S3 rows and the K3 rules both call it.
New anchor (exit 3 before anything is written): for every draw and eps (R1: all 4 sites x 5 seeds x 200 draws x 2 eps; R2: every draw of every cell run), the K3 machinery (per-candidate `fixed_sequence` + `choose_union`) with the bound set to the library `b1u` at delta/3 (called directly, no cache) reproduces the S3 row exactly (cert, cand, fpr, sens, dse, dso). Because S3 itself passes the stored REV-1 / E12 / E10 anchors, K3 with the same bound is tied to the stored S3 results. Reported in the summary under `anchors` (R1 `k3_b1u_vs_s3`, R2 `h`).
Details: lam / zse of a K3 row are those at the chosen candidate's certified point; exceptions, zero-SE and non-finite counts are per rule over all three candidates; AllCells is built for c0, c1s, c2s (about 50% more memory per worker in R1 than v3 for the AllCells part); the three extra rules add roughly 3 x the PPI-family evaluation cost (closed form, still cheap). In R2 the K3 rules are flagged `outside_iid_field_sampling` in the C2 cells like the other PPI-family rules.
Unit tests: `TestChooseUnion` (hand cases: fallback, single certified, tie order, highest share, no labelled positives).

## v5: 50 realisations per cell (R2 only; only `kgppi_sim_eval.py` changed, plus one test class)
`--reps` is replaced by `--seeds A-B` (41..90, default `41-45` = v4 behaviour, JSON rows, all v4 anchors, anchor e unchanged). Tasks = cells x seeds. Everything below applies when any seed is above 45 (npz mode).
Usage:
```
python3 -I -B kgppi_sim_eval.py --results_src <repo>/code/results_src --e10_json .. --e12_rows .. --simw3_rows .. --simw3_rows_sha256 <hex> \
  --seeds 41-90 --sim50_dir <DATA>/p5_fifty/fifty_20261124T211629Z --sim50_sha b16db5bd4ff6ff441c9b37240c831124fa8c944af6d4623e1c716505544dc8c2 \
  --sim50_dir <DATA>/p5_fifty/fifty_20261124T214602Z --sim50_sha 88baad0d6bc01063548bbe1c996dbce6434548cd45f47fe9705afbcf81fdb95b \
  --sim50_dir <DATA>/p5_fifty/fifty_20261125T094940Z --sim50_sha 6a04d4b9ad59f018fe758b581784f8466dfff3bb886593543935ee7f54e56306 \
  --sim50_dir <DATA>/p5_fifty/fifty_20261125T141231Z --sim50_sha c82330c224438bc041d6fac94c5a582aaf7525f023af2b5d716d33a1ed4910cf \
  --out <parent>/kgppi_sim_<UTC> [--workers 8] [--cells ..]
```
(`--sim50_dir` / `--sim50_sha` are repeated, same number of times, paired by position; each `sim50_rows.npz` sha is checked first.)
- Anchor i (seeds 46..90): every computed S3 and GEE_c1s row of every (design, cell, seed, draw, eps) equals the stored sim50 row exactly (cert, cand, fpr, sens, dse, dso), in EVERY stored run that contains the (design, cell, seed) group (e12:19 is in two runs: both compared, and they must agree with each other). A computed row without a stored counterpart, or a cell in no stored run, is an AnchorError (exit 3, nothing written). Streamed per finished task.
- Seeds 41..45 inside a 41-90 run keep the v4 anchors d and f (streamed, same exact comparisons), plus K3 (h) and the PPI-input probe (g, only if seed 41 is run). Anchor e stays "not_applicable" unless the seeds are exactly 41-45; when 41..45 are all run with 200 draws, an extra `e5` applies the same e10.json comparison to the orig5 block.
- Summary: each (cell, rule, eps) has blocks `orig5` (41-45), `new45` (46-90), `all50` (all seeds run; null when empty), each with the v4 metrics and MCSE = SD ddof 1 / sqrt(#realisations), coverage binomial SE and seed-cluster 90% interval, exceptions, zero-SE, non-finite, lambda; `seeds` lists the realisations of the block.
- Rows: `kgppi_sim_rows.npz` (columns as sim50_rows.npz: design, cell, seed, draw, eps, rule, cand, cert, fpr, sens, dse, dso; plus `lam` (nan = none) and `zse` (-1 = none); rule coded by `rule_names`, cand by `cand_names`, design by `design_names`), compressed; `run_meta.json`; `SHA256SUMS`. The npz is not byte-reproducible (zip timestamps), the summary is.
- Cost: 34 cells x 90 or 45 seeds = up to 3060 (41-90) or 1530 (46-90) tasks, each as cheap as in v4 (closed-form bounds, no BB / CB); memory about 0.3 GB per worker, about 1-2 GB in the parent for the columnar rows plus the e12 / simw3 reference rows when seeds 41-45 are included. Estimates, not measured.
