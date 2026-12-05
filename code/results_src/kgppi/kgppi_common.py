# P5a KG / PPI baselines: code shared by kgppi_dev_eval.py (R1) and kgppi_sim_eval.py (R2).  WRITTEN, NOT RUN, until 实验管理 approves.  No data access of its own.
# (An extra file beside the four requested ones: the extra rules need the identities of the drawn fields F, which m3_replay_lib.replay does not hand to its `extra` rules, so the draw loop
#  must be a copy, as m3_split_dev_eval.run_site_seed and simw3_baselines.replay_hook are copies.  One copy is kept here for both runs.)
# replay_kgppi = copy of m3_replay_lib.replay (ed9d1f17) with (i) the field-sampler hook of simw3_baselines.replay_hook (uniform_sampler = the library call rng.choice(len(fl), m, replace=False)),
#   (ii) the extra rules KGdf / KG0 / PPI (published) / PPIpp (published) / DIFFt (finite-population difference estimator) / GEE evaluated with the same fixed-sequence test (L.fixed_sequence; an exception in a bound = not certified, COUNTED per (eps, rule) and type, re-raised).
#   S3, B1u_c0, B1u_c1s are copied line for line; the random stream is consumed exactly as in the library (checked by the callers' anchors).
# PPI quantities are NOT re-derived: AllCells (m3_k12_dev_eval.AllCells, as used by m3_split_dev_eval.run_site_seed) gives
#   c_lab(F) = c_i (cells of the labelled fields), g_lab(F, t) = g_i(t) (cells >= t), w_stats(t, eps) = (sum_F w_f, population sd of w_f over all F site fields), w_f = g_f - eps c_f = zhat_f.
#   z_i = x_i - eps n_i, zhat_i = g_i - eps c_i, e_i = z_i - zhat_i exactly as m3_split_dev_eval line 132 / m3_k12_dev_eval line 154.  s2_F(zhat) with ddof=1 = (population sd)^2 F/(F-1)  (the only conversion).
from collections import Counter, defaultdict
import numpy as np
import kgppi_bounds as KB

DELTA = 0.10; EXC_SHARE = 0.01
METRICS = ("coverage", "cannot_certify", "sens", "ds_eps", "ds_own", "fpr_mean"); CORE = ("cert", "cand", "fpr", "sens", "dse", "dso")
NEW_KINDS = ("KGdf", "KG0", "PPI", "PPIpp", "DIFFt")


def uniform_sampler(rng, fl, m): return rng.choice(len(fl), m, replace=False)


def rules_for(cands):
    """[(rule name, candidate, kind)].  GEE_c1s is always run (anchor against the stored W3 / SIMW3 values and reported as a reference)."""
    r = [("GEE_c1s", "c1s", "GEE")]
    for k in cands:
        for b in NEW_KINDS: r.append((f"{b}_{k}", k, b))
    return r


class Stats:
    def __init__(self): self.exc = defaultdict(Counter); self.zero = Counter(); self.nonfinite = Counter(); self.k3_n = 0; self.k3_bad = []       # keys (eps, rule)

    def dump(self): return dict(exc={f"{e}|{n}": dict(c) for (e, n), c in self.exc.items()}, zero={f"{e}|{n}": int(v) for (e, n), v in self.zero.items()},
                                nonfinite={f"{e}|{n}": int(v) for (e, n), v in self.nonfinite.items()}, k3_n=int(self.k3_n), k3_bad=list(self.k3_bad[:5]))


def _close(a, b, tol): return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def probe_cells(L, E, pop, AC, bundle, D, F, d_, probe, site, sd):
    """Real-data anchors (v3), read-only, no random numbers.  At 3 grid points per candidate and both eps:
    (a) brute force sum_F zhat_f and s2_F(zhat) (ddof 1) from the per-field cells (pop["sc"][k], pop["g"], loop over the F site fields) vs the w_stats-derived values of the PPI path (rel tol 1e-9);
        also zhat of the labelled fields vs the brute-force per-field value (exact);
    (b) (probe["do_b"]) DIFFt at alpha = delta/3 equals the existing t-variant m3_k12_dev_eval.k1_ub(e, Sw, F, m, None, "t", key) wherever sd(e) > degenerate_tol(e) (rel tol 1e-12).
    Mismatches are appended to probe["bad"]; counts in probe["n_a"], probe["n_b"]."""
    if "cells" not in probe:
        g = pop["g"]; fl = list(pop["fl"]); o = np.argsort(g, kind="stable"); gs = g[o]; probe["cells"] = {}
        for k in AC:
            sc = pop["sc"][k][o]; probe["cells"][k] = {f: sc[np.searchsorted(gs, f, side="left"):np.searchsorted(gs, f, side="right")] for f in fl}
    m = len(F)
    for k in AC:
        grid = D[k][2]; js = sorted({0, len(grid) // 2, len(grid) - 1})
        for eps, _ in L.SETTINGS:
            for j in js:
                t = grid[j]; z, zh, Sw, s2F, Fn = bundle(k, eps, j)
                w = np.array([float((probe["cells"][k][f] >= t).sum()) - eps * len(probe["cells"][k][f]) for f in pop["fl"]])
                w_lab = np.array([float((probe["cells"][k][f] >= t).sum()) - eps * len(probe["cells"][k][f]) for f in F])
                S_bf = float(w.sum()); s2_bf = float(w.var(ddof=1)); probe["n_a"] += 1
                ok = len(w) == Fn and _close(S_bf, Sw, 1e-9) and _close(s2_bf, s2F, 1e-9) and np.allclose(w_lab, zh, rtol=0.0, atol=1e-9)
                if not ok: probe["bad"].append(("a", site, sd, d_, k, eps, int(j), S_bf, Sw, s2_bf, s2F, len(w), Fn))
                if probe.get("do_b"):
                    e = z - zh
                    if float(e.std(ddof=1)) > E.degenerate_tol(e):
                        u_d = KB.diff_ub_T_summary(z, zh, Sw, Fn, E.ALPHA)[0]; u_k = float(E.k1_ub(e, Sw, Fn, m, None, "t", ("kgppi_probe", site, eps)))
                        probe["n_b"] += 1
                        if not _close(u_d, u_k, 1e-12): probe["bad"].append(("b", site, sd, d_, k, eps, int(j), u_d, u_k))


K3_KINDS = ("PPI", "PPIpp", "DIFFt")


def choose_union(CEN, T, D, clicks):
    """Union over candidates and choice, EXACTLY the S3 block of m3_replay_lib.replay (lines 136-142; copied in the S3 block of replay_kgppi since v1, factored into this function in v4 so that S3 and the K3 rules call
    the same code).  T[k] = (tau, certified, j) from L.fixed_sequence on candidate k's own grid; D[k][4] = labelled positive scores of candidate k.  Among certified candidates: the largest share of labelled
    positives >= tau (ties: first in CEN order c0 > c1s > c2s; one certified candidate or no labelled positives: first certified).  None certified: fallback ('c0', largest grid threshold of c0, False).
    Returns (candidate, tau, certified)."""
    cert_c = [k for k in CEN if T[k][1]]
    if not cert_c: return "c0", T["c0"][0], False
    if len(cert_c) == 1 or clicks == 0: ch = cert_c[0]
    else:
        sl = [(D[k][4] >= T[k][0]).mean() for k in cert_c]; mxs = max(sl); ch = cert_c[[i for i, v in enumerate(sl) if v == mxs][0]]
    return ch, T[ch][0], True


def replay_kgppi(L, AllCells, W3, inp, sd, site, sampler, rules, stats, probe=None, E=None, k3=None):
    pop = L.population(inp, sd, site); fl, fl_neg, fl_posv = pop["fl"], pop["fl_neg"], pop["fl_posv"]; sens_at, fpr_at = pop["sens_at"], pop["fpr_at"]
    cands = sorted({k for _, k, kind in rules if kind in ("PPI", "PPIpp", "DIFFt")} | (set(L.CEN) if k3 else set())); AC = {k: AllCells(pop, k) for k in cands}
    key8, sidx = L.SITECFG[site]; ai = L.AI; rows = []; m = L.M
    rng = np.random.default_rng([20261022, key8, ai, sd, m, sidx])
    for d_ in range(L.NDRAW):
        sel_ = sampler(rng, fl, m); F = [fl[i] for i in sel_]; clicks = sum(len(fl_posv["c0"][f]) for f in F); ni = np.array([len(fl_neg["c0"][f]) for f in F])
        for eps, dl in L.SETTINGS:   # kept: consumes the stream exactly as REV-1 (R1-2 subsets)
            r_ = np.random.default_rng(int(rng.integers(1 << 30))); [r_.choice(n_, 2, replace=False) if n_ >= 2 else np.arange(n_) for n_ in ni]
        D = {}
        for k in L.CEN:
            negs = [fl_neg[k][f] for f in F]; pooled = np.concatenate(negs); grid = np.unique(np.quantile(pooled, 1-np.arange(L.G)/L.G))[::-1]
            X = np.stack([ni[i]-np.searchsorted(negs[i], grid, side="left") for i in range(m)]).astype(float)
            posl = np.concatenate([fl_posv[k][f] for f in F]) if clicks > 0 else np.array([]); D[k] = (negs, pooled, grid, X, posl)
        cache = {}; bcache = {}; cl = {k: AC[k].c_lab(F) for k in cands}

        def ubf(rule, k, j):
            if (rule, k, j) not in cache: cache[(rule, k, j)] = L.b1u(D[k][3][:, j], ni, 0.10 if rule == "U1" else 0.10/3)
            return cache[(rule, k, j)]

        def bundle(k, eps, j):
            """x_i, z_i, zhat_i of the labelled fields, sum_F zhat, s2_F(zhat) (ddof 1) at grid point j: cached, shared by PPI, PPIpp and DIFFt."""
            if (k, eps, j) not in bcache:
                t = D[k][2][j]; x = D[k][3][:, j]; z = x - eps*ni; zh = AC[k].g_lab(F, t) - eps*cl[k]; Sw, sw = AC[k].w_stats(t, eps); Fn = AC[k].F
                bcache[(k, eps, j)] = (z, zh, Sw, sw*sw*Fn/(Fn - 1), Fn)
            return bcache[(k, eps, j)]

        def rec(name, eps, k, t, cert, extra=None, store=True):
            sn = sens_at(k, t)
            row = dict(site=site, seed=sd, draw=d_, eps=eps, rule=name, cand=k, cert=bool(cert), fpr=float(fpr_at(k, t)), sens=float(sn),
                       dse=float(sn-pop["orac_unc"][eps]), dso=float(sn-pop["orac_own"][(k, eps)]), lam=None, zse=None); row.update(extra or {})
            if store: rows.append(row)
            return row

        def make_ub(name, k, kind, eps, aux, delta=DELTA):
            def ub(j):
                try:
                    if kind in ("GEE", "KGdf", "KG0"):
                        val = W3.gee_ub(D[k][3][:, j], ni) if kind == "GEE" else KB.kg_ub(D[k][3][:, j], ni, delta, kind == "KGdf")
                        if not np.isfinite(val): stats.nonfinite[(eps, name)] += 1       # still not certified (comparison with eps is False); counted
                        return val
                    z, zh, Sw, s2F, Fn = bundle(k, eps, j)
                    U, a = (KB.diff_ub_T_summary(z, zh, Sw, Fn, delta) if kind == "DIFFt" else KB.ppi_ub_T_summary(z, zh, Sw, s2F, Fn, delta) if kind == "PPI" else KB.ppipp_ub_T_summary(z, zh, Sw, s2F, Fn, delta))
                    aux[j] = a
                    if a["zero_se"]: stats.zero[(eps, name)] += 1
                    if not np.isfinite(U): stats.nonfinite[(eps, name)] += 1             # still not certified; counted
                    return 0.0 if (np.isfinite(U) and U <= 0) else 1.0           # as m3_k12_dev_eval.to_seq: with eps in {0.05, 0.10}, ub(j) <= eps iff UB_T <= 0; never converted to the FPR scale
                except Exception as e:
                    stats.exc[(eps, name)][type(e).__name__] += 1; raise
            return ub
        if probe is not None and sd == 41 and d_ < 3: probe_cells(L, E, pop, AC, bundle, D, F, d_, probe, site, sd)
        for eps, dl in L.SETTINGS:
            T3 = {k: L.fixed_sequence(D[k][2], lambda j, k=k: ubf("U3", k, j), eps) for k in L.CEN}
            ch, tau, cert = choose_union(L.CEN, T3, D, clicks); rec("S3", eps, ch, tau, cert)
            # v4 anchor: the K3 machinery (per candidate fixed sequence with a bound at delta/3, then choose_union) with the library bound b1u at delta/3 (called directly, no cache) must reproduce the S3 row exactly
            Tc = {k: L.fixed_sequence(D[k][2], lambda j, k=k: L.b1u(D[k][3][:, j], ni, DELTA/3), eps) for k in L.CEN}
            chc, tauc, certc = choose_union(L.CEN, Tc, D, clicks); r_s3 = rows[-1]; r_k3 = rec("S3chk_K3", eps, chc, tauc, certc, store=False)
            stats.k3_n += 1
            if not all(r_s3[f] == r_k3[f] for f in CORE): stats.k3_bad.append((site, sd, d_, eps, r_s3["cand"], r_k3["cand"]))
            for name, kind in (k3 or ()):
                auxk = {k: {} for k in L.CEN}
                Tk = {k: L.fixed_sequence(D[k][2], make_ub(name, k, kind, eps, auxk[k], delta=DELTA/3), eps) for k in L.CEN}
                chk, tauk, certk = choose_union(L.CEN, Tk, D, clicks); ex = {}
                if certk and Tk[chk][2] in auxk[chk]: a_ = auxk[chk][Tk[chk][2]]; ex = dict(lam=(a_["lam"] if kind == "PPIpp" else None), zse=bool(a_["zero_se"]))
                rec(name, eps, chk, tauk, certk, ex)
            for k in ("c0", "c1s"):
                t_, c_, _ = L.fixed_sequence(D[k][2], lambda j, k=k: ubf("U1", k, j), eps); rec("B1u_" + k, eps, k, t_, c_)
            for name, k, kind in rules:
                aux = {}; t_, c_, jj = L.fixed_sequence(D[k][2], make_ub(name, k, kind, eps, aux), eps)
                ex = {}
                if jj >= 0 and jj in aux: ex = dict(lam=(aux[jj]["lam"] if kind == "PPIpp" else None), zse=bool(aux[jj]["zero_se"]))
                rec(name, eps, k, t_, c_, ex)
    return rows



def summarise_cell(per, eps, ex, zero_eval, nonfinite, EB):
    """per: {seed: [rows]} of one (cell or site, rule, eps).  Layout of simw3_baselines.summarise plus lambda / zero_se / exceptions."""
    sds = sorted(per); vals = {mn: [] for mn in METRICS}; lam = []; n_cert = 0; z_cert = 0
    for sd in sds:
        R_ = per[sd]; fpr = np.array([r["fpr"] for r in R_])
        vals["coverage"].append(float((fpr <= eps).mean())); vals["cannot_certify"].append(float(1 - np.mean([r["cert"] for r in R_])))
        vals["sens"].append(float(np.mean([r["sens"] for r in R_]))); vals["ds_eps"].append(float(np.mean([r["dse"] for r in R_])))
        vals["ds_own"].append(float(np.mean([r["dso"] for r in R_]))); vals["fpr_mean"].append(float(fpr.mean()))
        for r in R_:
            if r["cert"]:
                n_cert += 1; z_cert += int(bool(r.get("zse")))
                if r.get("lam") is not None: lam.append(r["lam"])
    n = int(sum(len(per[sd]) for sd in sds)); cell = {"n": n, "n_realisations": len(sds)}
    for mn, v in vals.items():
        cell[mn] = dict(mean=float(np.mean(v)), per_realisation=v, mcse=(float(np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1 else None))
    c = cell["coverage"]["mean"]; cell["coverage"]["mcse_binomial"] = float(np.sqrt(c * (1 - c) / n))
    cell["coverage"]["ci90_seedcluster"] = EB.seed_cluster_ci(vals["coverage"]) if len(sds) == 5 else None
    nex = int(sum(ex.values()))
    cell.update(n_bound_exceptions=nex, exception_types=[[k, v] for k, v in sorted(ex.items(), key=lambda kv: (-kv[1], kv[0]))[:3]], flag=("exceptions>1%" if nex > EXC_SHARE * n else None),
                n_zero_se_evaluations=int(zero_eval), n_nonfinite_ub=int(nonfinite), n_certified=int(n_cert), n_zero_se_at_certified=int(z_cert), mean_lambda_at_certified=(float(np.mean(lam)) if lam else None))
    return cell


def require_keys(obj, keys, label, exc):
    """Anchor-file layout check (v2): print the top-level keys (or the keys of the first element of a list) and raise exc (-> exit 3, nothing written) if an expected key is missing."""
    import sys
    first = obj[0] if isinstance(obj, list) and obj and isinstance(obj[0], dict) else obj
    have = sorted(first) if isinstance(first, dict) else []
    kind = f"list of {len(obj)}, keys of the first element" if isinstance(obj, list) else "top-level keys"
    missing = [k for k in keys if k not in have]
    if missing:
        print(f"ANCHOR FILE LAYOUT: {label}: expected keys {list(keys)} missing {missing}; {kind}: {have[:60]}", file=sys.stderr)
        raise exc((label, "missing keys", missing, have[:60]))


def forbidden_arg(arg):
    """v3: confirmatory-site filter on WHOLE path components / words only (a path such as .../simlink/... is not refused).  A component is split into words at non-alphanumerics;
    refused when a word is iml, m5, r8, or starts with plasmo / sudan (case-insensitive).  (m3_replay_lib.Inputs keeps its own substring assertion for iml / plasmo: that assert, if it fires, exits 3 via the AssertionError mapping.)"""
    import re
    for comp in re.split(r"[\\/=]", str(arg)):
        for w in re.split(r"[^A-Za-z0-9]+", comp.lower()):
            if w in ("iml", "m5", "r8") or w.startswith("plasmo") or w.startswith("sudan"): return True
    return False


def gate(argv):
    """Exit 4 before anything is read: confirmatory-site word in an argument, or a confirmatory-site module already imported."""
    import re, sys
    bad = [a for a in argv if forbidden_arg(a)]
    if bad: print("GATE (exit 4): confirmatory-site word in argument:", bad[:3], file=sys.stderr); sys.exit(4)
    mods = [m for m in sys.modules if re.match(r"^(m5_|e8_|r8_|e7_)", m.split(".")[-1])]
    if mods: print("GATE (exit 4): confirmatory-site module loaded:", mods[:3], file=sys.stderr); sys.exit(4)


def check_probe(results, label, need_b):
    """Parent side of the real-data anchors: every site / cell must have been probed on seed 41 (n_a > 0, and n_b > 0 if need_b); any mismatch = anchor failure (returns list of problems)."""
    probs = []; n_a = n_b = 0
    for t in results:
        p = t.get("probe")
        if p is None: continue
        probs += list(p["bad"][:5]); n_a += p["n_a"]; n_b += p["n_b"]
        if p["n_a"] == 0 or (need_b and p["n_b"] == 0): probs.append(("no probe points", label(t), p["n_a"], p["n_b"]))
    if n_a == 0: probs.append(("no probe at all", n_a, n_b))
    return probs, n_a, n_b


K3_RULES = [(f"{b}_K3", b) for b in K3_KINDS]


def check_k3(results):
    """Parent side of the v4 anchor: K3 machinery with b1u at delta/3 == stored-path S3 rows on every draw x eps (cert, cand, fpr, sens, dse, dso exactly).  Returns (problems, n_compared)."""
    n = sum(t["stats"]["k3_n"] for t in results); bad = [b for t in results for b in t["stats"]["k3_bad"]]
    probs = list(bad[:5]) + ([("no K3 comparison made", n)] if n == 0 else [])
    return probs, n
