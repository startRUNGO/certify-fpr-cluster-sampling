# P5a Sudan confirmation: step "construct" (SPEC v2 section 2).  VM, CPU.  WRITTEN, NOT RUN.  Does not import torch and loads no classifier.
# Stages (each is a separate invocation with its own ledger step and its own NEW directory <SUD>/construct_<UTC>/):
#   calib    r0 grid 30..140 step 5 on ALL images of each subsite; only the detection count D_i; r0 = middle of the count plateau (all r0 minimising |median(D_i/GT_i) - 1|); sanity check: the median detected radius at r0 must lie in [0.6 r0, 1.4 r0], else STOP (erratum E2 part 2).
#            GT_i = cell_count_gt only.  No crop is written.  Output calib_report.json.
#   montage  24 detections per subsite (default_rng([20261204, 1 if GS else 2])) drawn on the original image with a green circle, no score.  Output montage_{GS,SOR}.png.
#   full     writes crops and manifest.csv only if every gate holds for a subsite (calib sha, excluded <= 10%, ratio median in [0.70, 1.15], --visual_ok).
# VERBATIM, NOT RE-IMPLEMENTED: the detector segments below are copied text of vendor/e7_crop_v2.py (sha 5432a2fe, asserted); at start-up the script reads that file and its own
#   source and asserts, line by line after stripping indentation, that every '# >>> verbatim e7 a-b' block equals those lines (as m5_construct.py:4-6).  The e7 module itself is
#   NOT imported (its top level reads Lacuna data).  bs (labelled boxes) is [] here, so the line-57 overlap exclusion is a no-op (prereg 3.1).
# Usage: python -I -B sudan_construct.py --stage calib --sud <SUD> --index_dir <SUD>/index_<UTC> --index_sha <sha of index.csv> --out <SUD>/construct_<UTC>
#        python -I -B sudan_construct.py --stage montage ... --calib_report <calib dir>/calib_report.json --calib_sha <sha>
#        python -I -B sudan_construct.py --stage full ... --calib_report .. --calib_sha .. --visual_ok GS,SOR
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sudan_caps  # noqa: E402,F401
import argparse  # noqa: E402
import csv  # noqa: E402
import json  # noqa: E402
from multiprocessing import Pool  # noqa: E402
from pathlib import Path  # noqa: E402
import numpy as np  # noqa: E402
import cv2  # noqa: E402
import sudan_common as C  # noqa: E402

cv2.setNumThreads(1)
E7_BLOCKS = [(7, 7), (21, 23), (30, 30), (41, 43), (47, 54), (55, 61)]
R0_GRID = tuple(range(30, 145, 5))          # 30, 35, ..., 140 (23 values; original image pixels)
RATIO_LO, RATIO_HI = 0.50, 1.50              # image level (prereg 3.3)
EXCL_MAX_NUM, EXCL_MAX_DEN = 1, 10           # excluded share <= 10 %, exact integer arithmetic
MED_LO, MED_HI = 0.70, 1.15                  # subsite level: median ratio of retained images
VISUAL_N = 24
MONTAGE_KEY = 20261204
MAX_CROP_BYTES = 6 * 10**9
SUBSITES = ("GS", "SOR")
# >>> verbatim e7 7-7
PAD = 5
# <<<
# >>> verbatim e7 21-23
def iou(a, b):
    ix = max(0, min(a[2], b[2])-max(a[0], b[0])); iy = max(0, min(a[3], b[3])-max(a[1], b[1])); i = ix*iy
    u = (a[2]-a[0])*(a[3]-a[1])+(b[2]-b[0])*(b[3]-b[1])-i; return i/u if u > 0 else 0.0
# <<<


def crop_box(box, W, H):
    # >>> verbatim e7 30-30
    x0 = max(box[0]-PAD, 0); y0 = max(box[1]-PAD, 0); x1 = min(box[2]+PAD, W); y1 = min(box[3]+PAD, H)
    # <<<
    return x0, y0, x1, y1


def detect(img, r0v, bs=()):
    """e7 detection of one image with this subsite's r0.  Returns (kept, n_raw): kept = [(cx, cy, r)] in original coordinates, in the e7 order."""
    s = "sudan"; r0 = {s: r0v}; out = {}
    # >>> verbatim e7 41-43
    sc = 20.0/r0[s]; sm = cv2.resize(img, None, fx=sc, fy=sc, interpolation=cv2.INTER_LINEAR); g = cv2.GaussianBlur(sm[:, :, 1], (0, 0), 2)
    circ = cv2.HoughCircles(g, cv2.HOUGH_GRADIENT, dp=1, minDist=20, param1=30, param2=15, minRadius=12, maxRadius=28)
    circ = [] if circ is None else circ[0]; out["n_raw"] = len(circ); dets = [(c[0]/sc, c[1]/sc, c[2]/sc) for c in circ]
    # <<<
    # >>> verbatim e7 47-54
    gray = sm.mean(2); m = (gray > 40).astype(np.uint8); n, lab, stats, _ = cv2.connectedComponentsWithStats(m)
    if n > 1:
        big = 1+int(np.argmax(stats[1:, cv2.CC_STAT_AREA])); mask = (lab == big).astype(np.uint8)
        ff = mask.copy(); h, w = ff.shape; fm = np.zeros((h+2, w+2), np.uint8); inv = (1-mask).astype(np.uint8)*255
        cv2.floodFill(inv, fm, (0, 0), 0)   # remaining 255 = holes
        mask = ((mask > 0) | (inv > 0)).astype(np.uint8)
    else: mask = np.zeros_like(m)
    dt = cv2.distanceTransform(mask, cv2.DIST_L2, 5); kept = []
    # <<<
    # >>> verbatim e7 55-61
    for (cx, cy, r), c in zip(dets, circ):
        box = (cx-r, cy-r, cx+r, cy+r)
        if any(iou(box, b[:4]) >= 0.1 for b in bs): continue
        ix, iy = int(round(c[0])), int(round(c[1]))
        if not (0 <= iy < dt.shape[0] and 0 <= ix < dt.shape[1]) or dt[iy, ix] < 2*c[2]: continue
        if any(((cx-kx)**2+(cy-ky)**2)**0.5 < r for kx, ky, kr in kept): continue
        kept.append((cx, cy, r))
    # <<<
    return kept, out["n_raw"]


def check_own_verbatim(root):
    """Vendor sha asserted, then every verbatim block of this file equals the vendor lines (and exactly the required set is present)."""
    C.assert_frozen_shas(root, ["e7_crop_v2"])
    ref = C.frozen_path(root, "e7_crop_v2").read_text().splitlines()
    return C.check_verbatim(Path(__file__).read_text(), ref, "e7", E7_BLOCKS)


# ---- pure rules (unit-tested) ---------------------------------------------------------------------------------------------------------------------
def ratio_stat(D, gt):
    """Median-count-ratio statistic of one r0 is |median_i(D_i / GT_i) - 1| (prereg v3 3.2); this helper gives one image's ratio D/GT (D = 0 gives 0.0)."""
    assert gt > 0, ("GT cell count must be positive", gt)
    return D / gt


class R0Stop(AssertionError):
    """Step (b) of the r0 rule failed (prereg v4 3.2): the confirmation STOPS, nothing is adjusted."""


def plateau_r0(D_by_r0, gts, grid=R0_GRID):
    """Step (a): statistic per r0 = |median_i(D_i/GT_i) - 1|; the plateau is the sorted list of ALL r0 that reach the minimum (exact float equality).
    Returns (plateau, {r0: statistic})."""
    stat = {}
    for r0 in grid:
        ratios = np.array([ratio_stat(int(d), int(g)) for d, g in zip(D_by_r0[r0], gts)], float)
        stat[r0] = float(abs(np.median(ratios) - 1.0))
    m = min(stat.values())
    return sorted(r0 for r0 in grid if stat[r0] == m), stat


def plateau_mid(plateau):
    """Middle grid point of the plateau (index (n - 1) // 2; the smaller of two when n is even)."""
    return plateau[(len(plateau) - 1) // 2]


WINDOW_LO, WINDOW_HI = 0.6, 1.4      # e7 accepts Hough radii 12..28 after scaling by 20/r0, i.e. 0.6 r0 .. 1.4 r0 in original pixels (e7 lines 41-42)


def radius_window(r0):
    return WINDOW_LO * r0, WINDOW_HI * r0


def check_radius_window(r0, radii):
    """Pre-registered sanity check (erratum E2, part 2): the median detected radius at the chosen r0 must lie inside the acceptance window [0.6 r0, 1.4 r0] (inclusive); otherwise
    STOP (R0Stop).  Also reports the share of detections within 1 original pixel of the lower boundary (and within 1 scaled pixel).  The median is DESCRIPTION plus this check only:
    it never changes r0."""
    radii = np.asarray(radii, float)
    if len(radii) == 0:
        raise R0Stop("no detection at the chosen r0: the radius check cannot be made")
    lo, hi = radius_window(r0)
    med = float(np.median(radii))
    info = dict(window=[lo, hi], median_radius=med, n_detections=int(len(radii)), share_within_1px_of_lower_boundary=float(np.mean(radii <= lo + 1.0)),
                share_within_1_scaled_px_of_lower_boundary=float(np.mean(radii <= lo + r0 / 20.0)))
    if not (lo <= med <= hi):
        raise R0Stop(("median detected radius outside the acceptance window", r0, med, lo, hi))
    return info


def select_r0(D_by_r0, gts, radii_fn, grid=R0_GRID):
    """Erratum E2 part 2.  r0 = middle of the count plateau (rule (a) only; in v3 the radius step (b) is removed).  radii_fn(r0) -> radii (original px) of all calibration detections at r0
    (called once, at the chosen r0), used for the window check only.  Returns dict(r0, plateau, plateau_mid, statistic, + the check_radius_window info)."""
    plateau, stat = plateau_r0(D_by_r0, gts, grid)
    mid = plateau_mid(plateau)
    info = check_radius_window(mid, radii_fn(mid))
    return dict(r0=mid, plateau=plateau, plateau_mid=mid, statistic=stat, **info)


def ratio_keep(D, gt):
    """Image level rule: keep iff 0.50 <= D/GT <= 1.50 (both ends inclusive)."""
    r = D / gt
    return RATIO_LO <= r <= RATIO_HI


def subsite_gate(Ds, gts, visual_ok):
    """Subsite level rule (prereg 3.3).  Constructed iff excluded share <= 10 % (exact), median ratio of the kept images in [0.70, 1.15], and visual_ok."""
    n = len(Ds)
    ratios = [D / g for D, g in zip(Ds, gts)]
    keep = [ratio_keep(D, g) for D, g in zip(Ds, gts)]
    n_ex = n - sum(keep)
    kept_ratios = [r for r, k in zip(ratios, keep) if k]
    med = float(np.median(kept_ratios)) if kept_ratios else None
    ok_ex = EXCL_MAX_DEN * n_ex <= EXCL_MAX_NUM * n
    ok_med = med is not None and MED_LO <= med <= MED_HI
    return dict(n_images=n, n_excluded=n_ex, excluded_share=(n_ex / n if n else None), median_ratio_kept=med, ok_excluded=bool(ok_ex), ok_median=bool(ok_med),
                ok_visual=bool(visual_ok), constructed=bool(ok_ex and ok_med and visual_ok), keep=keep, ratios=ratios)


def construction_decision(gates):
    """gates: {subsite: subsite_gate}.  Returns the constructed subsites; if there are none the confirmation stops (prereg 3.3)."""
    ok = [s for s in SUBSITES if s in gates and gates[s]["constructed"]]
    return ok


# ---- I/O -----------------------------------------------------------------------------------------------------------------------------------------
def read_index(index_dir, index_sha):
    p = Path(index_dir) / "index.csv"
    assert C.sha256_file(p) == index_sha, "index.csv sha differs from --index_sha"
    with open(p, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert [int(r["row"]) for r in rows] == list(range(len(rows))), "index rows are not in row order"
    for r in rows:
        r["cell_count_gt"] = int(r["cell_count_gt"])
    return rows


def load_bgr(path):
    img = cv2.imread(str(path), cv2.IMREAD_COLOR)
    assert img is not None, ("cannot read image", str(path))
    return img


def _calib_work(a):
    path, r0s = a
    img = load_bgr(path)
    return [len(detect(img, r0)[0]) for r0 in r0s]


def _detect_work(a):
    path, r0 = a
    img = load_bgr(path)
    kept, n_raw = detect(img, r0)
    return [(float(cx), float(cy), float(r)) for cx, cy, r in kept], int(n_raw), int(img.shape[1]), int(img.shape[0])


def _crop_work(a):
    """Re-read the image, cut the crops of the stored detections, write each with 'xb'.  Returns the manifest fields."""
    path, kept, outdir, relnames = a
    img = load_bgr(path)
    H, W = img.shape[:2]
    res = []
    for j, ((cx, cy, r), rel) in enumerate(zip(kept, relnames)):
        x0, y0, x1, y1 = crop_box((int(cx - r), int(cy - r), int(cx + r), int(cy + r)), W, H)
        if x1 - x0 < 2 or y1 - y0 < 2:
            res.append((j, None, None, (x0, y0, x1, y1), r))
            continue
        ok, buf = cv2.imencode(".png", img[y0:y1, x0:x1], [cv2.IMWRITE_PNG_COMPRESSION, 1])
        assert ok
        b = buf.tobytes()
        C.write_x(Path(outdir) / rel, b)
        res.append((j, rel, C.sha256_bytes(b), (x0, y0, x1, y1), r))
    return res


def _pool(n):
    return Pool(n, maxtasksperchild=8)


def stage_calib(a, rows, out):
    out.mkdir(parents=False)
    rep = dict(stage="calib", r0_grid=list(R0_GRID), index_csv_sha256=a.index_sha, per_subsite={})
    for s in SUBSITES:
        rs = [r for r in rows if r["subsite"] == s]
        with _pool(a.workers) as pool:
            D = pool.map(_calib_work, [(Path(a.sud) / r["png_relpath"], list(R0_GRID)) for r in rs], chunksize=2)
        D_by_r0 = {r0: [int(d[i]) for d in D] for i, r0 in enumerate(R0_GRID)}
        gts = [r["cell_count_gt"] for r in rs]
        def radii_fn(r0, rs=rs):
            with _pool(a.workers) as pool:
                det = pool.map(_detect_work, [(Path(a.sud) / r["png_relpath"], r0) for r in rs], chunksize=2)
            return [rad for d in det for (_cx, _cy, rad) in d[0]]
        res = select_r0(D_by_r0, gts, radii_fn)
        rep["per_subsite"][s] = dict(n_images=len(rs), r0=res["r0"], plateau=res["plateau"], plateau_mid=res["plateau_mid"], median_detected_radius=res["median_radius"], radius_window=res["window"], n_detections_at_r0=res["n_detections"],
                                     share_within_1px_of_lower_boundary=res["share_within_1px_of_lower_boundary"], share_within_1_scaled_px_of_lower_boundary=res["share_within_1_scaled_px_of_lower_boundary"],
                                     abs_median_ratio_minus_1={str(k): v for k, v in res["statistic"].items()},
                                     D_by_r0={str(k): v for k, v in D_by_r0.items()}, gt=gts, field_id=[r["field_id"] for r in rs])
    rep["script_sha256"] = C.sha256_file(__file__); rep["common_sha256"] = C.sha256_file(C.HERE / "sudan_common.py")
    C.write_json_x(out / "calib_report.json", rep)
    C.write_sums(out)


def load_calib(path, sha):
    assert C.sha256_file(path) == sha, "calib_report.json sha differs from --calib_sha"
    rep = json.load(open(path))
    assert rep["stage"] == "calib" and tuple(rep["r0_grid"]) == R0_GRID
    return rep


def draw_tile(img, cx, cy, r, size=200):
    """Original image around the detection (window +-3 r, zero padded) with the green detection circle.  No score is drawn."""
    h = int(round(3 * r)); x0, y0 = int(round(cx)) - h, int(round(cy)) - h
    win = np.zeros((2 * h, 2 * h, 3), np.uint8)
    sx0, sy0, sx1, sy1 = max(x0, 0), max(y0, 0), min(x0 + 2 * h, img.shape[1]), min(y0 + 2 * h, img.shape[0])
    if sx1 > sx0 and sy1 > sy0:
        win[sy0 - y0:sy1 - y0, sx0 - x0:sx1 - x0] = img[sy0:sy1, sx0:sx1]
    t = cv2.resize(win, (size, size), interpolation=cv2.INTER_AREA)
    cv2.circle(t, (size // 2, size // 2), int(round(r * size / (2 * h))), (0, 255, 0), 2)
    return t


def stage_montage(a, rows, out, calib):
    out.mkdir(parents=False)
    rep = dict(stage="montage", calib_sha256=a.calib_sha, index_csv_sha256=a.index_sha, per_subsite={})
    for s in SUBSITES:
        rs = [r for r in rows if r["subsite"] == s]
        r0 = int(calib["per_subsite"][s]["r0"])
        with _pool(a.workers) as pool:
            det = pool.map(_detect_work, [(Path(a.sud) / r["png_relpath"], r0) for r in rs], chunksize=2)
        pool_ = [(i, j) for i, d in enumerate(det) for j in range(len(d[0]))]
        assert len(pool_) >= VISUAL_N, ("fewer detections than montage tiles", s, len(pool_))
        rng = np.random.default_rng([MONTAGE_KEY, 1 if s == "GS" else 2])
        pick = [pool_[k] for k in rng.choice(len(pool_), VISUAL_N, replace=False)]
        tiles = []
        for i, j in pick:
            img = load_bgr(Path(a.sud) / rs[i]["png_relpath"])
            cx, cy, r = det[i][0][j]
            tiles.append(draw_tile(img, cx, cy, r))
        grid = np.vstack([np.hstack(tiles[k * 6:(k + 1) * 6]) for k in range(4)])
        ok, buf = cv2.imencode(".png", grid); assert ok
        C.write_x(out / f"montage_{s}.png", buf.tobytes())
        rep["per_subsite"][s] = dict(r0=r0, n_detections=len(pool_), picks=[dict(field_id=rs[i]["field_id"], j=j) for i, j in pick])
    rep["script_sha256"] = C.sha256_file(__file__)
    C.write_json_x(out / "montage_report.json", rep)
    C.write_sums(out)


def stage_full(a, rows, out, calib):
    visual = {x for x in a.visual_ok.split(",") if x}
    assert visual <= set(SUBSITES), ("--visual_ok lists an unknown subsite", visual)
    det, gates = {}, {}
    for s in SUBSITES:
        rs = [r for r in rows if r["subsite"] == s]
        r0 = int(calib["per_subsite"][s]["r0"])
        with _pool(a.workers) as pool:
            det[s] = pool.map(_detect_work, [(Path(a.sud) / r["png_relpath"], r0) for r in rs], chunksize=2)
        Ds = [len(d[0]) for d in det[s]]
        assert Ds == calib["per_subsite"][s]["D_by_r0"][str(r0)], ("detection counts differ from the calib report", s)   # same code, same r0, same images
        gates[s] = subsite_gate(Ds, [r["cell_count_gt"] for r in rs], s in visual)
    ok = construction_decision(gates)
    out.mkdir(parents=False)
    rep = dict(stage="full", calib_sha256=a.calib_sha, index_csv_sha256=a.index_sha, visual_ok=sorted(visual), constructed=ok, per_subsite={}, script_sha256=C.sha256_file(__file__))
    cols = ["file", "subsite", "patient_id", "field_id", "idx", "label", "x0", "y0", "x1", "y1", "r", "png_sha256", "crop_sha256"]
    man = []
    total = 0
    for s in SUBSITES:
        rs = [r for r in rows if r["subsite"] == s]
        g = gates[s]
        info = dict(r0=int(calib["per_subsite"][s]["r0"]), constructed=g["constructed"], gate={k: v for k, v in g.items() if k not in ("keep", "ratios")},
                    excluded_images=[dict(field_id=r["field_id"], D=len(d[0]), gt=r["cell_count_gt"], ratio=ratio) for r, d, ratio, k in zip(rs, det[s], g["ratios"], g["keep"]) if not k],
                    ratio_quantiles_all=[float(x) for x in np.quantile(g["ratios"], [0, .25, .5, .75, 1])], image_sizes=sorted({(d[2], d[3]) for d in det[s]}),
                    objects_per_kept_field=None, patients_images=None)
        if g["constructed"]:
            (out / "crops" / s).mkdir(parents=True)
            jobs, meta = [], []
            for r, d, k in zip(rs, det[s], g["keep"]):
                if not k:
                    continue
                rel = [f"crops/{s}/r{int(r['row']):04d}_{j:03d}.png" for j in range(len(d[0]))]
                jobs.append((Path(a.sud) / r["png_relpath"], d[0], out, rel)); meta.append(r)
            with _pool(a.workers) as pool:
                res = pool.map(_crop_work, jobs, chunksize=2)
            n_small, per_field = 0, []
            for r, rr in zip(meta, res):
                n_here = 0
                for j, rel, csha, (x0, y0, x1, y1), rad in rr:
                    if rel is None:
                        n_small += 1
                        continue
                    n_here += 1
                    total += (out / rel).stat().st_size
                    man.append([rel[len("crops/"):], s, r["patient_id"], r["field_id"], j, 0, x0, y0, x1, y1, f"{rad:.6f}", r["png_sha256"], csha])
                per_field.append(n_here)
                assert total <= MAX_CROP_BYTES, ("crop volume above 6 GB", total)
            info["objects_per_kept_field"] = dict(min=int(min(per_field)), median=float(np.median(per_field)), max=int(max(per_field)), total=int(sum(per_field)))
            info["crops_smaller_than_2px_skipped"] = int(n_small)
            pc = {}
            for r in meta:
                pc[r["patient_id"]] = pc.get(r["patient_id"], 0) + 1
            info["patients_images"] = dict(sorted({k: pc[k] for k in pc}.items()))
        rep["per_subsite"][s] = info
    rep["crop_bytes_total"] = int(total)
    with open(out / "manifest.csv", "x", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(cols)
        w.writerows(man)
    C.write_x(out / "crop_sha256.txt", "".join(f"{m[12]}  {m[0]}\n" for m in man))
    C.write_json_x(out / "full_report.json", rep)
    C.write_sums(out)       # top-level files only; crop shas are in crop_sha256.txt and manifest.csv
    return bool(ok)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", required=True, choices=("calib", "montage", "full"))
    ap.add_argument("--sud", default=C.SUD_DEFAULT)
    ap.add_argument("--index_dir", required=True)
    ap.add_argument("--index_sha", required=True)
    ap.add_argument("--calib_report", default=None)
    ap.add_argument("--calib_sha", default=None)
    ap.add_argument("--visual_ok", default=None, help="comma list of subsites whose montage was judged >= 20/24 whole cells (full stage)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--root", default=str(C.P5_ROOT), help="frozen root (holds results_src/m5/vendor/e7_crop_v2.py)")
    ap.add_argument("--ledger", default=None)
    ap.add_argument("--workers", type=int, default=int(os.environ.get("NPROC", "1")))
    a = ap.parse_args(argv)
    out = C.check_out_name(a.out, "construct")
    if a.stage in ("montage", "full"):
        assert a.calib_report and a.calib_sha, "--calib_report and --calib_sha are required"
    if a.stage == "full":
        assert a.visual_ok is not None, "--visual_ok is required (may be empty)"
    check_own_verbatim(a.root)                                    # frozen vendor sha + verbatim blocks, before the study is touched
    C.require_ledger_open(a.ledger or str(Path(a.sud) / "LEDGER_sudan.tsv"), "construct-" + a.stage)     # before any image is read
    rows = read_index(a.index_dir, a.index_sha)
    if a.stage == "calib":
        stage_calib(a, rows, out)
    elif a.stage == "montage":
        stage_montage(a, rows, out, load_calib(a.calib_report, a.calib_sha))
    else:
        ok = stage_full(a, rows, out, load_calib(a.calib_report, a.calib_sha))
        if not ok:
            print("no subsite constructed: the confirmation stops (prereg 3.3); see full_report.json", out)
            sys.exit(2)
    print("written", out)


if __name__ == "__main__":
    main()
