# P5a Sudan confirmation: step "index" (SPEC v2 section 1).  VM, CPU.  WRITTEN, NOT RUN.
# Reads the two GT tables and the file list, writes index.csv (row order of the whole study), index_report.json, SHA256SUMS in a NEW <SUD>/index_<UTC>/.
# (E2: --exclude_list / --exclude_sha: undecodable source images are removed with their GT row; 406 -> 405 asserted; patient counts unchanged.)
# (E1: FETCH_LOG.tsv, SHA256SUMS, Thumbs.db and NOT_USED_* are ignored and counted; any other non-PNG file still stops.)
# Reads image FILE BYTES only (sha256 of every PNG, prereg section 11 item 2); no pixel is decoded.  infected_count_gt is used for one assertion only.
# Usage: python -I -B sudan_index.py --sud <DATA>/p5a_sudan_20261204T114455Z --out <DATA>/p5a_sudan_20261204T114455Z/index_<UTC>
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sudan_caps  # noqa: E402,F401
import argparse  # noqa: E402
import csv  # noqa: E402
import re  # noqa: E402
from collections import Counter  # noqa: E402
from dataclasses import dataclass, field  # noqa: E402
from pathlib import Path  # noqa: E402
import sudan_common as C  # noqa: E402

SUBSITES = ("GS", "SOR")
IMG_COLS = ("image_id", "image_name", "image", "image_file", "file_name", "filename", "file")
CELL_COLS = ("cell_count_gt", "cell_count", "cell_counts", "cells", "num_cells")
INF_COLS = ("infected_count_gt", "infected_count", "infected_counts", "parasitized_count")
KEY_MODES = ("stem", "relpath", "parent")


@dataclass
class Expect:
    n_png: int = C.N_PNG
    n_thumbs: int = C.N_THUMBS
    n_cells: int = C.N_CELLS_GT
    sites: dict = field(default_factory=lambda: dict(C.EXPECT_SITES))   # subsite -> (patients, images) BEFORE the exclusion list is applied
    n_final: int = None          # images after the exclusion list (E2); None = n_png (no exclusion expected)
    sites_final: dict = None     # subsite -> (patients, images) after the exclusion; None = sites


def load_exclude(path, sha):
    """Exclusion list (E2, undecodable source images): tsv with header png_relpath<TAB>reason; its sha256 must equal `sha`.  Returns [dict(png_relpath, reason)]."""
    assert sha, "the exclusion list needs its sha256 (--exclude_sha)"
    assert C.sha256_file(path) == sha, "exclusion list sha differs from --exclude_sha"
    lines = [ln for ln in Path(path).read_text(encoding="utf-8-sig").splitlines() if ln.strip()]
    assert lines and lines[0].split("\t")[:2] == ["png_relpath", "reason"], "exclusion list header must be png_relpath<TAB>reason"
    out = []
    for ln in lines[1:]:
        f = ln.split("\t")
        assert len(f) >= 2 and f[0].strip() and f[1].strip(), ("exclusion list line needs png_relpath and a non-empty reason", ln)
        out.append(dict(png_relpath=f[0].strip(), reason=f[1].strip()))
    assert len({e["png_relpath"] for e in out}) == len(out), "duplicate path in the exclusion list"
    return out


def match_exclusion(rows, entry):
    """Exact png_relpath, or a UNIQUE path suffix (e.g. 'SOR/0010b_1/x.png' for 'stageB2/SOR/0010b_1/x.png')."""
    p = entry["png_relpath"]
    hit = [r for r in rows if r["png_relpath"] == p] or [r for r in rows if r["png_relpath"].endswith("/" + p)]
    assert len(hit) == 1, ("exclusion entry does not match exactly one image", p, len(hit))
    return hit[0]


def resolve_col(headers, candidates, override, what):
    """Case-insensitive column lookup.  Exactly one header must match; otherwise fail and show the headers (the manager then passes --col_*)."""
    norm = {h.strip().lower(): h for h in headers}
    if override:
        assert override.strip().lower() in norm, (what, "override column not in header", override, list(headers))
        return norm[override.strip().lower()]
    hits = [norm[c] for c in candidates if c in norm]
    assert len(hits) == 1, (what, "cannot resolve the column uniquely; pass --col_* explicitly", hits, list(headers))
    return hits[0]


def norm_image_key(v):
    v = str(v).strip()
    return v[:-4] if v.endswith(".png") else v   # SOR carries a '.png' suffix, GS does not


def load_gt(csv_path, subsite, cols=None):
    """GT table (utf-8-sig, CRLF) -> list of dicts(key, patient_id, cells, infected, line)."""
    cols = cols or {}
    with open(csv_path, "r", encoding="utf-8-sig", newline="") as fh:
        rd = csv.reader(fh)
        header = next(rd)
        ci = resolve_col(header, IMG_COLS, cols.get("image"), "image")
        cp = resolve_col(header, (C.PATIENT_COL,), cols.get("patient"), "patient")
        cc = resolve_col(header, CELL_COLS, cols.get("cells"), "cells")
        cn = resolve_col(header, INF_COLS, cols.get("infected"), "infected")
        ix = {h: i for i, h in enumerate(header)}
        out = []
        for n, r in enumerate(rd, start=2):
            if not any(x.strip() for x in r):
                continue
            assert len(r) == len(header), ("ragged GT row", str(csv_path), n)
            try:
                cells = int(r[ix[cc]].strip())
                inf = int(r[ix[cn]].strip())
            except ValueError:
                raise AssertionError(("GT count is not an integer", str(csv_path), n))
            pid = r[ix[cp]].strip()
            assert pid and "|" not in pid, ("bad patient_id", str(csv_path), n, pid)
            key = norm_image_key(r[ix[ci]])
            assert key, ("empty image id", str(csv_path), n)
            out.append(dict(key=key, patient_id=pid, cells=cells, infected=inf, line=n, subsite=subsite))
    keys = [g["key"] for g in out]
    assert len(set(keys)) == len(keys), ("duplicate image id in GT table", str(csv_path), [k for k, v in Counter(keys).items() if v > 1][:5])
    return out


IGNORED_NAMES = ("FETCH_LOG.tsv", "SHA256SUMS", "Thumbs.db")     # known non-image files of the download folders (erratum E1)


def list_images(sud, n_thumbs_expected):
    """stageB + stageB2.  Collected: *.png whose name does not start with NOT_USED_.  Ignored and COUNTED per class: FETCH_LOG.tsv, SHA256SUMS, Thumbs.db, and anything named NOT_USED_*
    (file, or everything below a NOT_USED_ directory).  Any OTHER file stops the run.  Thumbs.db must number exactly n_thumbs_expected.  Returns (pngs, ignored_counts)."""
    sud = Path(sud)
    pngs = []
    ignored = {n: 0 for n in IGNORED_NAMES}
    ignored["NOT_USED_*"] = 0
    for top in ("stageB", "stageB2"):
        base = sud / top
        assert base.is_dir(), ("missing directory", str(base))
        for dp, dns, fns in os.walk(base, followlinks=False):
            keep_dirs = []
            for d in sorted(dns):
                if d.startswith("NOT_USED_"):
                    ignored["NOT_USED_*"] += sum(len(f) for _p, _d, f in os.walk(Path(dp) / d, followlinks=False))
                else:
                    keep_dirs.append(d)
            dns[:] = keep_dirs
            for fn in sorted(fns):
                if fn.startswith("NOT_USED_"):
                    ignored["NOT_USED_*"] += 1
                    continue
                if fn in IGNORED_NAMES:
                    ignored[fn] += 1
                    continue
                assert fn.endswith(".png"), ("unexpected non-PNG file in the image folders", str(Path(dp) / fn))
                rel = (Path(dp) / fn).relative_to(sud)
                parts = rel.parts
                assert len(parts) >= 3 and parts[1] in SUBSITES, ("path has no GS/SOR component under stageB*/", str(rel))
                pngs.append(dict(relpath=str(rel), subsite=parts[1], parts=parts))
    assert ignored["Thumbs.db"] == n_thumbs_expected, ("Thumbs.db count", ignored["Thumbs.db"], n_thumbs_expected)
    return pngs, ignored


def image_key(parts, mode):
    name = parts[-1][:-4]
    if mode == "stem":
        return name
    if mode == "relpath":
        return "/".join(parts[2:])[:-4]
    if mode == "parent":
        return parts[-2]
    raise AssertionError(("bad key mode", mode))


def patient_from_path(relpath):
    """Only used when PATIENT_RE is set (cross-check); never when PATIENT_SOURCE == 'gt' and PATIENT_RE is None."""
    mo = re.search(C.PATIENT_RE, relpath)
    assert mo, ("PATIENT_RE does not match", relpath)
    return mo.group(1)


def check_png_sums(sud, sums_path, computed, pin):
    """SHA256SUMS_406_png_preseal.txt: pinned sha, 406 lines, and every listed sha equals the one computed here for the same file."""
    if pin is not None:
        assert C.sha256_file(sums_path) == pin, ("png sums file sha differs from the pin", str(sums_path))
    listed = {}
    for ln in Path(sums_path).read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        h, n = ln.split(None, 1)
        n = n.strip().lstrip("*")
        if n.startswith("./"):
            n = n[2:]
        if n.startswith(str(sud).rstrip("/") + "/"):
            n = n[len(str(sud).rstrip("/")) + 1:]
        assert n not in listed, ("duplicate path in png sums", n)
        listed[n] = h
    if set(listed) != set(computed):   # tolerate a differently rooted listing: unique suffix match
        remap = {}
        for rel in computed:
            hit = [n for n in listed if rel == n or rel.endswith("/" + n) or n.endswith("/" + rel)]
            assert len(hit) == 1, ("png sums path does not match a file uniquely", rel, hit)
            remap[hit[0]] = rel
        assert len(remap) == len(listed) == len(computed), ("png sums and file list differ in size", len(listed), len(computed))
        listed = {remap[n]: h for n, h in listed.items()}
    assert set(listed) == set(computed), "png sums and file list differ"
    bad = [r for r in computed if listed[r] != computed[r]]
    assert not bad, ("png sums differ from the computed shas", bad[:5])
    return len(listed)


def build_index(sud, *, expect=None, pins="real", sums_path=None, key_mode="stem", cols=None, exclude=None):
    """Returns (rows, report).  pins='real' asserts the pinned shas; pins=None skips them (unit tests on synthetic trees only)."""
    expect = expect or Expect()
    sud = Path(sud)
    assert key_mode in KEY_MODES
    assert C.PATIENT_SOURCE in ("gt", "path")
    if C.PATIENT_SOURCE == "path":
        assert C.PATIENT_RE, "PATIENT_SOURCE = 'path' needs PATIENT_RE"
    gt, gt_sha = {}, {}
    for s in SUBSITES:
        p = sud / "stageA" / s / "thin" / "GT" / "Negative Samples.csv"
        assert p.is_file(), ("GT table missing", str(p))
        gt_sha[s] = C.sha256_file(p)
        if pins is not None:
            assert gt_sha[s] == C.PIN_GT[s], ("GT table sha differs from the pin", s, gt_sha[s])
        gt[s] = load_gt(p, s, cols)
    allgt = gt["GS"] + gt["SOR"]
    assert len(allgt) == expect.n_png, ("GT rows", len(allgt), expect.n_png)
    assert all(g["infected"] == 0 for g in allgt), "infected_count_gt is not all zero"     # the only use of this column
    assert sum(g["cells"] for g in allgt) == expect.n_cells, ("GT cell total", sum(g["cells"] for g in allgt), expect.n_cells)
    assert all(g["cells"] > 0 for g in allgt), "a GT cell count is not positive"

    pngs, ignored = list_images(sud, expect.n_thumbs)
    n_thumbs = ignored["Thumbs.db"]
    assert len(pngs) == expect.n_png, ("PNG count", len(pngs), expect.n_png)
    by_key = {s: {g["key"]: g for g in gt[s]} for s in SUBSITES}
    used = Counter()
    rows = []
    computed = {}
    for im in pngs:
        s = im["subsite"]
        k = image_key(im["parts"], key_mode)
        g = by_key[s].get(k)
        assert g is not None, ("image has no GT row in its own subsite", im["relpath"], k)
        used[(s, k)] += 1
        pid = g["patient_id"]
        if C.PATIENT_RE is not None:   # cross-check source (both available -> GT wins, and they must agree)
            assert patient_from_path(im["relpath"]) == pid, ("patient_id from path differs from the GT table", im["relpath"], pid)
        h = C.sha256_file(sud / im["relpath"])
        computed[im["relpath"]] = h
        stem = im["parts"][-1][:-4]
        assert "|" not in stem, ("'|' in an image name", stem)
        rows.append(dict(subsite=s, patient_id=pid, name=im["parts"][-1], field_id=f"{s}|{pid}|{stem}", png_relpath=im["relpath"], png_sha256=h, cell_count_gt=g["cells"]))
    assert all(v == 1 for v in used.values()), ("a GT row is matched by more than one image", [k for k, v in used.items() if v > 1][:5])
    assert len(used) == expect.n_png and all((g["subsite"], g["key"]) in used for g in allgt), "GT rows and images are not in one-to-one correspondence"
    assert len({r["field_id"] for r in rows}) == len(rows), "duplicate field_id"
    assert len({(r["subsite"], r["patient_id"], r["name"]) for r in rows}) == len(rows), "duplicate file name within a patient"
    assert len({r["png_relpath"] for r in rows}) == len(rows), "duplicate relative path"

    # E2: images whose source file cannot be decoded are excluded together with their own GT row (per image).  The criterion depends on the pixel file only (never on GT counts or scores).
    n_before, cells_before = len(rows), sum(r["cell_count_gt"] for r in rows)
    excluded = []
    if exclude:
        drop = {}
        for e in exclude:
            r = match_exclusion(rows, e)
            drop[r["png_relpath"]] = e["reason"]
        rows_all = rows
        rows = [r for r in rows_all if r["png_relpath"] not in drop]
        assert len(rows) == len(rows_all) - len(drop), "exclusion bookkeeping"
        for r in rows_all:
            if r["png_relpath"] in drop:
                excluded.append(dict(png_relpath=r["png_relpath"], field_id=r["field_id"], subsite=r["subsite"], patient_id=r["patient_id"], cell_count_gt=r["cell_count_gt"], reason=drop[r["png_relpath"]],
                                     patient_images_remaining=sum(1 for q in rows if q["patient_id"] == r["patient_id"])))
        assert all(x["patient_images_remaining"] >= 1 for x in excluded), "an exclusion removes the last image of a patient"
    n_final = expect.n_final if expect.n_final is not None else expect.n_png
    sites_final = expect.sites_final if expect.sites_final is not None else expect.sites
    assert len(rows) == n_final, ("images after the exclusion", len(rows), n_final)

    pat_sites = {}
    for r in rows:
        pat_sites.setdefault(r["patient_id"], set()).add(r["subsite"])
    assert all(len(v) == 1 for v in pat_sites.values()), ("a patient appears in two subsites", [p for p, v in pat_sites.items() if len(v) > 1][:5])
    per_site = {}
    for s, (npat, nimg) in sites_final.items():
        rs = [r for r in rows if r["subsite"] == s]
        per_site[s] = dict(patients=len({r["patient_id"] for r in rs}), images=len(rs), cells_gt=sum(r["cell_count_gt"] for r in rs))
        assert (per_site[s]["patients"], per_site[s]["images"]) == (npat, nimg), ("subsite patients / images", s, per_site[s], (npat, nimg))
    rows.sort(key=lambda r: (r["subsite"], r["patient_id"], r["name"]))   # Python string order (prereg 2.3)
    for i, r in enumerate(rows):
        r["row"] = i
    if pins is not None or sums_path is not None:
        n_sums = check_png_sums(sud, sums_path or (sud / "SHA256SUMS_406_png_preseal.txt"), computed, C.PIN_PNG_SUMS if pins is not None else None)
    else:
        n_sums = None
    dist = {s: dict(sorted(Counter(Counter(r["patient_id"] for r in rows if r["subsite"] == s).values()).items())) for s in per_site}
    report = dict(stage="index", n_png=len(rows), n_thumbs_dropped=n_thumbs, ignored_files_by_class=ignored, n_gt_rows=len(allgt), gt_cells_total=sum(g["cells"] for g in allgt), per_site=per_site,
                  images_per_patient_distribution=dist, patient_source=C.PATIENT_SOURCE, patient_col=C.PATIENT_COL, patient_re=C.PATIENT_RE, image_key_mode=key_mode,
                  gt_sha256=gt_sha, png_sums_lines_verified=n_sums, png_sums_pin=(C.PIN_PNG_SUMS if pins is not None else None), pins_asserted=pins is not None,
                  n_png_before_exclusion=n_before, gt_cells_total_before_exclusion=cells_before, n_excluded=len(excluded), excluded_images=excluded,
                  gt_cells_total_after_exclusion=sum(r["cell_count_gt"] for r in rows), n_gt_rows_after_exclusion=len(rows))
    return rows, report


def write_index(out, rows, report):
    out = Path(out)
    out.mkdir(parents=False, exist_ok=False)
    cols = ["row", "field_id", "subsite", "patient_id", "png_relpath", "png_sha256", "cell_count_gt"]
    with open(out / "index.csv", "x", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r[c] for c in cols])
    report = dict(report, script_sha256=C.sha256_file(__file__), common_sha256=C.sha256_file(C.HERE / "sudan_common.py"), index_csv_sha256=C.sha256_file(out / "index.csv"))
    C.write_json_x(out / "index_report.json", report)
    C.write_sums(out)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sud", default=C.SUD_DEFAULT)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ledger", default=None, help="default <sud>/LEDGER_sudan.tsv")
    ap.add_argument("--png_sums", default=None)
    ap.add_argument("--key_mode", default="stem", choices=KEY_MODES)
    ap.add_argument("--exclude_list", required=True, help="tsv png_relpath<TAB>reason of undecodable source images (erratum E2)")
    ap.add_argument("--exclude_sha", required=True, help="sha256 of the exclusion list")
    for k in ("image", "patient", "cells", "infected"):
        ap.add_argument("--col_" + k, default=None)
    a = ap.parse_args(argv)
    out = C.check_out_name(a.out, "index")
    C.require_ledger_open(a.ledger or str(Path(a.sud) / "LEDGER_sudan.tsv"), "index")    # before any file of the study is read
    cols = dict(image=a.col_image, patient=a.col_patient, cells=a.col_cells, infected=a.col_infected)
    exclude = load_exclude(a.exclude_list, a.exclude_sha)
    exp = Expect(n_final=C.N_PNG - len(exclude), sites_final={"GS": C.EXPECT_SITES["GS"], "SOR": (C.EXPECT_SITES["SOR"][0], C.EXPECT_SITES["SOR"][1] - 1)})
    assert len(exclude) == 1 and exp.n_final == 405, "E2 expects exactly one excluded image (SOR: 209 -> 208) and 405 images in total"
    rows, report = build_index(a.sud, expect=exp, pins="real", sums_path=a.png_sums, key_mode=a.key_mode, cols=cols, exclude=exclude)
    assert all(x["subsite"] == "SOR" for x in report["excluded_images"]), "E2 expects the excluded image to be in SOR"
    write_index(out, rows, report)
    print("written", out)
    print("index.csv sha256", C.sha256_file(out / "index.csv"))


if __name__ == "__main__":
    main()
