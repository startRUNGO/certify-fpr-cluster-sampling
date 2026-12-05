# P5a extra baselines: Korn–Graubard df-adjusted (KGdf) and field-level PPI / PPI++ (spec v1, 实验管理 2026-12-05)
NATURE: comparison baselines only. Development sites (re-readable) and synthetic designs. NO confirmation site (PlasmoCount, IML, M5, Sudan, NIH test) is touched.
No existing rule, constant, grid, stream or baseline definition is changed. Nothing is selected from these results. Every cell is reported.

## Common frame (identical to W3 / SIMW3 baselines CB, GEE, BB)
- Single centering candidate, rows for c1s (main, as Table 3) and c0 (record); level delta = 0.10; eps in {0.10, 0.05}; m = 22 fields.
- REV-1 fixed-sequence test on the same descending grid as S3/B1u (m3_replay_lib.fixed_sequence); a bound exception = "not certified", COUNTED per (site/cell, eps, rule) and type; cell flagged if exceptions > 1% of draws.
- Per grid point tau: x_i (labelled negatives >= tau), n_i (labelled negatives) for the 22 drawn fields; p_hat = X/N. For PPI also, for EVERY site field f in F (unlabelled): c_f (cells), g_f(tau) (cells with centered score >= tau); and for the 22 labelled fields z_i = x_i - eps n_i, zhat_i = g_i - eps c_i, e_i = z_i - zhat_i (exactly the quantities of Split-Select, manuscript Sec. split6; reuse the existing code that computes sum_F w for SPLIT, do not re-derive).

## B1. KGdf (Korn & Graubard 1998, df-adjusted design-effect Clopper–Pearson)
- V = m/(m-1) * sum_i (x_i - p_hat n_i)^2 / N^2   (the same sandwich variance as GEE in m3_w3_baselines.gee_ub; reuse it).
- if 0 < p_hat < 1 and V > 0: n_star = p_hat (1 - p_hat) / V, then n_star = min(n_star, N)   (KG98 cap); else n_star = N.
- df adjustment: n_df = n_star * ( t_{N-1, 1-delta} / t_{m-1, 1-delta} )^2 ; x_df = p_hat * n_df.
- UB = Beta^{-1}(1 - delta, x_df + 1, n_df - x_df); UB = 1 if x_df >= n_df.  Certify tau iff UB <= eps.
- Rule names KGdf_c1s, KGdf_c0.  Also record (no extra cost) KG0 = same without the df factor (n_df = n_star): rule names KG0_c1s, KG0_c0 (shows what the df correction does).

## B2. Field-level PPI (Angelopoulos et al. 2023, lambda = 1) and PPI++ (power-tuned lambda)
Target: certify p(tau) <= eps  <=>  T = sum_{f in F} z_f <= 0.  Fields are the units; the 22 labelled fields are a simple random sample of the F site fields; prediction zhat_f is available for all F.
- PPI (lambda = 1): T_hat = sum_F zhat_f + F * mean_i(e_i);  SE = F * sd(e, ddof=1)/sqrt(m) * sqrt(1 - m/F);  UB_T = T_hat + t_{m-1,1-delta} * SE; certify iff UB_T <= 0.
- PPI++: lambda_hat = Cov(z, zhat)/((1 + m/F) Var(zhat)) on the 22 labelled fields (ddof=1), clipped to [0, 1]; lambda_hat = 1 if Var(zhat) = 0.
  T_hat = lambda * sum_F zhat_f + F * mean_i(z_i - lambda zhat_i);
  SE^2 = F^2 [ lambda^2 s2_F(zhat)/F + s2_m(z - lambda zhat)/m * (1 - m/F) ], s2 with ddof=1, s2_F over all F fields (the labelled fields are part of F; this is the plain practice, kept, not corrected).
  UB_T = T_hat + t_{m-1,1-delta} SE; certify iff UB_T <= 0.  lambda_hat recomputed at every grid point (record lambda at the certified tau).
- Rule names PPI_c1s, PPI_c0, PPIpp_c1s, PPIpp_c0.
- Edge: sd(e) = 0 -> SE = 0 (kept, as the plain method; counted in a "zero_se" counter per cell, not patched).

## Runs
R1 development sites: the 4 development sites of the SPLIT dev evaluation (bbbc041_all, mpidb_full, lacuna_B, old MP-IDB), 5 seeds x 200 draws, both eps, both candidates, exactly the REV-1 draws.
   Anchors before writing (exit 3, nothing written): replay self-check (S3, B1u_c0, B1u_c1s vs stored REV-1, 1e-12); GEE_c1s recomputed in this loop equals the stored W3 GEE_c1s cell values (coverage, cannot_certify, sens, ds_eps, ds_own) on the 3 W3 sites within 1e-12.
R2 simulation: SIMW3 framework unchanged (E10 10 cells + E12 24 cells, 5 realisations x 200 draws, same streams and anchors b-e of simw3_baselines.py), with KGdf/KG0/PPI/PPIpp as the extra rules (c1s only, as SIMW3).
   Extra anchor: GEE_c1s recomputed equals the stored SIMW3 GEE_c1s rows.
Output metrics per cell/rule/eps: n, coverage, cannot_certify, sens, ds_eps, ds_own, fpr_mean (+ per-seed values, MC SE, seed-cluster 90% interval as E10/E12), bound exceptions, zero_se count, mean lambda (PPI++).
New directories kgppi_dev_<UTC>/ and kgppi_sim_<UTC>/; 'x' mode; allow_nan=False; SHA256SUMS.

## Tests (unit, toy inputs; run on the VM by 实验管理 only)
- KG0 with V = p_hat(1-p_hat)/N gives n_star = N and equals plain Clopper–Pearson.
- KGdf with m - 1 = N - 1 equals KG0.
- KGdf is monotone: UB(KGdf) >= UB(KG0).
- PPI with zhat = z on all fields gives T_hat = T exactly and SE = 0.
- PPI++ with lambda forced to 1 equals PPI; lambda clipping at 0 gives the classical (labels-only) mean estimator.
- Hand-computed 3-field example for each bound.
