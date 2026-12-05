# P5a extra baselines (SPEC_kgppi_v1.md c9f7bbce + 实验管理 decisions, v2): Korn-Graubard df-adjusted bound (KGdf, KG0), published PPI, published PPI++, and the finite-population difference estimator DIFFt.
# Pure functions, numpy / scipy only.  WRITTEN, NOT RUN, until 实验管理 approves.  No data, no file access, no randomness.
#
# B1. KGdf (Korn & Graubard 1998, df-adjusted design-effect Clopper-Pearson).  Per grid point: x_i (labelled negatives >= tau), n_i (labelled negatives) of the m fields.  N = sum n_i, p_hat = sum x_i / N.
#   V      = m/(m-1) * sum_i (x_i - p_hat n_i)^2 / N^2                    (the sandwich variance of m3_w3_baselines.gee_ub, same expression)
#   if 0 < p_hat < 1 and V > 0:  n_star = p_hat (1 - p_hat) / V, then n_star = min(n_star, N)   (KG98 cap);   else n_star = N
#   KGdf:  n_df = n_star * ( t_{N-1, 1-delta} / t_{m-1, 1-delta} )^2 ;   KG0: n_df = n_star (no df factor)
#   x_df   = p_hat * n_df ;   UB = Beta^{-1}(1 - delta; x_df + 1, n_df - x_df);   UB = 1 if x_df >= n_df.     Certify tau iff UB <= eps.
#
# B2. Target: p(tau) <= eps  <=>  T = sum_{f in F} z_f <= 0, z_f = x_f - eps n_f.  m labelled fields (simple random sample of the F site fields); zhat_f = g_f - eps c_f for all F (label-free, counts all cells);
#   e_i = z_i - zhat_i on the labelled fields.  s2 = variance with ddof 1; s2_F over all F fields (labelled fields included); s2_m over the m labelled fields.  z_q = standard normal quantile.
#   PPI    (published PPI mean CI, Angelopoulos et al. 2023, fields as iid units, lambda = 1):  T_hat = sum_F zhat + F mean_m(e);   Var = F^2 [ s2_F(zhat)/F + s2_m(e)/m ]  (NO finite-population factor);
#          UB_T = T_hat + z_{1-delta} sqrt(Var);   certify iff UB_T <= 0.
#   PPIpp  (published PPI++, Angelopoulos, Duchi, Zrnic 2023):  lambda_hat = Cov_m(z, zhat) / ((1 + m/F) s2_F(zhat)), clipped to [0, 1], lambda_hat = 1 if s2_F(zhat) = 0 (Cov_m with ddof 1);
#          T_hat = lambda sum_F zhat + F mean_m(z - lambda zhat);   Var = F^2 [ lambda^2 s2_F(zhat)/F + s2_m(z - lambda zhat)/m ];  UB_T = T_hat + z_{1-delta} sqrt(Var);   certify iff UB_T <= 0.
#          lambda_hat is recomputed at every grid point.  With lambda forced to 1, PPIpp equals PPI exactly.
#   DIFFt  (finite-population difference estimator = the v1 "PPI"; sum_F zhat treated as known):  T_hat = sum_F zhat + F mean_m(e);   SE = F sd_m(e)/sqrt(m) sqrt(1 - m/F);
#          UB_T = T_hat + t_{m-1, 1-delta} SE;   certify iff UB_T <= 0.
#   DIFFt vs PPI differ in exactly three places: the finite-population factor (1 - m/F) on the e-variance, the s2_F(zhat)/F term, and the quantile (t_{m-1} vs normal).
#   Edge: sd(e) = 0 (PPI, DIFFt) or sd(z - lambda zhat) = 0 (PPIpp) -> aux["zero_se"] flag (labelled-residual sd; SE is never patched; for PPI / PPIpp SE can stay > 0 through the s2_F term).
#   Tolerance of the flag and of s2_F(zhat) = 0: 1e-9 max(1, max|v|) on the sd scale (shared `degenerate_tol` of m3_k12_dev_eval); SE itself is never forced to 0.
#
# Functions:
#   kg_ub(x, n, delta, df_adjust) -> float;  kg_detail(...) -> dict;  kg_from_V(p_hat, V, N, m, delta, df_adjust) -> dict (core, used by the tests)
#   ppi_ub_T / ppipp_ub_T(z_lab, zhat_lab, zhat_all, F, delta[, lam]) and diff_ub_T(z_lab, zhat_lab, zhat_all, F, delta) -> (UB_T, aux)
#   *_summary variants: the unlabelled fields enter only through sum_F zhat_f and s2_F(zhat) (what the evaluation scripts compute exactly from all cells):
#       ppi_ub_T_summary(z, zh, S, s2F, F, delta);  ppipp_ub_T_summary(z, zh, S, s2F, F, delta, lam=None);  diff_ub_T_summary(z, zh, S, F, delta)
#   aux keys: lam, T_hat, SE, zero_se (bool), crit (quantile used), F, m.   `lam=` in ppipp_ub_T forces lambda (test hook; the evaluation never uses it).
import numpy as np
from scipy.stats import beta as betad, norm, t as tdist


def _tcrit(delta, df): return float(tdist.ppf(1.0 - delta, df))


def _zcrit(delta): return float(norm.ppf(1.0 - delta))


def _tol(v):
    v = np.asarray(v, float)
    return 1e-9 * max(1.0, float(np.abs(v).max())) if v.size else 1e-9


# ---------------------------------------------------------------- B1: Korn-Graubard

def kg_from_V(p_hat, V, N, m, delta, df_adjust):
    """Core of B1 given p_hat, the sandwich variance V of p_hat, N = sum n_i and m fields."""
    N = float(N)
    if m < 2 or N < 2: raise ValueError(("KG needs m >= 2 and N >= 2", m, N))
    if 0.0 < p_hat < 1.0 and V > 0.0: n_star = min(p_hat * (1.0 - p_hat) / V, N)
    else: n_star = N
    fac = (_tcrit(delta, int(round(N)) - 1) / _tcrit(delta, m - 1)) ** 2 if df_adjust else 1.0
    n_df = n_star * fac; x_df = p_hat * n_df
    ub = 1.0 if x_df >= n_df else float(betad.ppf(1.0 - delta, x_df + 1.0, n_df - x_df))
    return dict(ub=ub, n_star=float(n_star), n_df=float(n_df), x_df=float(x_df), df_factor=float(fac), V=float(V), p_hat=float(p_hat))


def kg_detail(x, n, delta, df_adjust):
    x = np.asarray(x, float); n = np.asarray(n, float); m = len(n)
    if m < 2 or n.sum() < 2: raise ValueError(("KG needs m >= 2 and N >= 2", m, float(n.sum())))
    N = n.sum(); p = x.sum() / N
    V = m / (m - 1) * ((x - p * n) ** 2).sum() / N ** 2          # same expression as m3_w3_baselines.gee_ub
    return kg_from_V(p, V, N, m, delta, df_adjust)


def kg_ub(x, n, delta, df_adjust):
    return kg_detail(x, n, delta, df_adjust)["ub"]


# ---------------------------------------------------------------- B2: PPI, PPI++, DIFFt

def _prep(z_lab, zhat_lab, F):
    z = np.asarray(z_lab, float); zh = np.asarray(zhat_lab, float); m = len(z)
    if len(zh) != m or m < 2: raise ValueError(("needs m >= 2 labelled fields with matching zhat", m, len(zh)))
    if F < 2: raise ValueError(("needs F >= 2", F))
    return z, zh, m, max(1.0 - m / F, 0.0)


def diff_ub_T_summary(z_lab, zhat_lab, sum_zhat_all, F, delta):
    """DIFFt: finite-population difference estimator, t_{m-1} quantile (the v1 'PPI')."""
    z, zh, m, fpc2 = _prep(z_lab, zhat_lab, F); e = z - zh; sd = float(e.std(ddof=1))
    T_hat = float(sum_zhat_all) + F * float(e.mean()); SE = F * sd / np.sqrt(m) * np.sqrt(fpc2); tc = _tcrit(delta, m - 1)
    return float(T_hat + tc * SE), dict(lam=1.0, T_hat=float(T_hat), SE=float(SE), zero_se=bool(sd <= _tol(e)), crit=tc, F=int(F), m=int(m))


def ppipp_ub_T_summary(z_lab, zhat_lab, sum_zhat_all, s2F_zhat, F, delta, lam=None):
    """Published PPI++ (normal quantile, no finite-population factor)."""
    z, zh, m, _ = _prep(z_lab, zhat_lab, F); s2F = float(s2F_zhat)
    if lam is None:
        if np.sqrt(max(s2F, 0.0)) <= _tol(zh): lam = 1.0                 # s2_F(zhat) = 0 (tolerance on the sd scale)
        else:
            cov = float(((z - z.mean()) * (zh - zh.mean())).sum() / (m - 1)); lam = float(min(max(cov / ((1.0 + m / F) * s2F), 0.0), 1.0))
    lam = float(lam); r = z - lam * zh
    T_hat = lam * float(sum_zhat_all) + F * float(r.mean())
    var = F ** 2 * (lam ** 2 * s2F / F + float(r.var(ddof=1)) / m); SE = float(np.sqrt(max(var, 0.0))); zc = _zcrit(delta)
    return float(T_hat + zc * SE), dict(lam=lam, T_hat=float(T_hat), SE=SE, zero_se=bool(float(r.std(ddof=1)) <= _tol(r)), crit=zc, F=int(F), m=int(m))


def ppi_ub_T_summary(z_lab, zhat_lab, sum_zhat_all, s2F_zhat, F, delta):
    """Published PPI mean CI (lambda = 1): exactly ppipp with lambda forced to 1."""
    return ppipp_ub_T_summary(z_lab, zhat_lab, sum_zhat_all, s2F_zhat, F, delta, lam=1.0)


def _all_summary(zhat_all, F):
    za = np.asarray(zhat_all, float)
    if len(za) != F: raise ValueError(("len(zhat_all) != F", len(za), F))
    return float(za.sum()), float(za.var(ddof=1))


def ppi_ub_T(z_lab, zhat_lab, zhat_all, F, delta):
    S, s2F = _all_summary(zhat_all, F); return ppi_ub_T_summary(z_lab, zhat_lab, S, s2F, F, delta)


def ppipp_ub_T(z_lab, zhat_lab, zhat_all, F, delta, lam=None):
    S, s2F = _all_summary(zhat_all, F); return ppipp_ub_T_summary(z_lab, zhat_lab, S, s2F, F, delta, lam=lam)


def diff_ub_T(z_lab, zhat_lab, zhat_all, F, delta):
    S, _ = _all_summary(zhat_all, F); return diff_ub_T_summary(z_lab, zhat_lab, S, F, delta)
