# P5a 苏丹站 勘误 E2（两部分：不可解码图像的规则；r0 规则）

- **写成时间**：2026-12-05T11:24Z（`date -u`）。
- **发现时间**：(1) construct-calib 在真实数据上触发预注册的 STOP（R0Stop）：**2026-12-05T10:59Z**；(2) 诊断因 `SOR/0010b_1/20210314_135819_Thin.png` 无法解码而停止：**2026-12-05T11:05Z**。
- 对象：已封存的 `P5a_Sudan_confirmation_prereg_SEALED_v4.md`（sha 67845197）及其脚本（`scripts_sudan_v3e1/`）。
- 两项改动都发生在读取任何分数之前，不依赖任何分类结果；判定规则（S3、SPLIT6_DE、C-1 至 C-3）、常数和随机流没有改变。

## 第一部分：不可解码图像的规则

### 1.1 事实
- SOR 的 `SOR/0010b_1/20210314_135819_Thin.png`：cv2 读不了，PIL 报 "image file is truncated"。该文件的 sha256 等于预封存清单（`SHA256SUMS_406_png_preseal.txt`，65cda828），下载时 zip 的 CRC 也通过，所以源压缩包里的这个文件本身就是残缺的，不是下载或拷贝损坏。
- 实验管理对全部 406 张图做了解码检查（cv2 加 PIL 完整加载，只读像素），**只有这 1 张失败**。
- 该文件在 stageB/stageB2 的 PNG 清单里、在 GT 表里有对应行（406 = 406），所以 index 步按原规则把它算进 SOR 209 张。

### 1.2 规则（新增）
凡是源数据里无法完整解码的图像，**排除，并把它自己的 GT 行一起排除，按图像计**（不是整个病人）。
- **判据**：cv2 读不出（`cv2.imread` 返回 None），或 PIL 完整加载（`Image.open(...).load()`）报错。判据只依赖像素文件本身，**与 GT 计数和任何分类结果、分数都无关**，因此不可能依结果选择。
- **执行**：排除清单是 tsv（列 `png_relpath`、`reason`），其 sha256 在 index 命令行里给出并断言；index 步先按原规则读取全部 406 个文件并核对 `SHA256SUMS_406_png_preseal.txt`（pin、逐文件 sha 全部相等，含被排除的那张），再从抽样框中移除被排除的图像及其 GT 行；移除后断言总数 405、GS 45 人 197 张、SOR 45 人 208 张（病人数不变）。被排除图像、原因、其病人的剩余图像数写入 `index_report.json`（`excluded_images`）。排除清单里的任何一项不能精确匹配一张图，或排除后病人数变化（即排除了某病人的唯一一张图），一律 STOP。
- **覆盖面**：此规则适用于所有后续步骤，被排除的图像不进入 calib 的 D_i/GT_i 统计、构造、推理和评估。构造和推理脚本读 index.csv，所以不需要另外改动。以后若再发现不可解码的图像，必须再写勘误，不得自动跳过（诊断脚本的 `--decode_check` 遇到失败即 STOP）。

### 1.3 影响
- SOR：209 → 208 张图；GS 不变（197）；总计 406 → 405；GT 细胞总数 107,239 减去被排除图像的 `cell_count_gt`（数值见 index_report.json 的 `gt_cells_total_after_exclusion`，不在本草稿里预填）。
- 病人数不变（GS 45、SOR 45），**前提：病人 0010b_1 在排除后至少还有 1 张图**。我没有访问 VM 上的 index.csv，所以没有核实该病人的图像数；index 步的断言（`patient_images_remaining >= 1` 与 SOR 45 人）会在运行时核实，并把数字写进报告。请在封存勘误前用 index.csv 核实：`awk -F, '$3=="SOR" && $4=="<该病人的 patient_id>"' index.csv | wc -l`（注意文件夹名 0010b_1 不一定等于 GT 的 patient_id，以 index.csv 第 4 列为准）。
- 对判定规则（S3、SPLIT6_DE、C-1 至 C-3）、常数、随机流没有任何改变；样本量略减（一张图，约占 SOR 的 0.5%）。一个已知的小影响：行序（index.csv 的 row）在被排除图像之后的 SOR 行整体前移 1，field_id 不变。
- 与 E1 的关系：E1 改的是文件过滤；E2 改的是按像素文件可解码性排除。两者都在读取任何分数之前，都不依赖结果。

### 1.4 新旧文件
- 新脚本目录：`scripts_sudan_v3e2/`（相对 `scripts_sudan_v3e1/` 只有 `sudan_index.py` 与 `test_sudan_index.py` 不同，其余逐字节相同）。
```
旧 028b9ac844d90f6ca4fdb9a7cf678e2fc115b911fa2afa4fc8f827d001f53ecb  scripts_sudan_v3e1/sudan_index.py
新 ea29926e743b3db290b07de67a5a5f3f1bc86cde1630dbf9f826f90fc519dd57  scripts_sudan_v3e2/sudan_index.py
旧 8987a097ec36120eb3dd063d5cdcb19bbe5acc17e7a55878042283d7938617b5  scripts_sudan_v3e1/test_sudan_index.py
新 8a355c7a18ad681a879f0571cdc4cb468c932851591a5ee324d926bf4761c6cf  scripts_sudan_v3e2/test_sudan_index.py
```
- 新 index 命令多两个必填参数：`--exclude_list <tsv> --exclude_sha <sha>`；脚本内断言恰好 1 张被排除且在 SOR（406 → 405，SOR 209 → 208）。
- 诊断脚本：`scripts_sudan_diag_v2/sudan_calib_diag_v2.py`（`--exclude_list`、`--decode_check`）。

## 第二部分：r0 规则（取消 (b) 步，只用计数平台，加半径窗合理性检查）

### 2.1 事件
- 10:59Z，construct-calib 在 GS 上触发 R0Stop，因为计数平台只有 [70]，而在 r0 = 70 上检出半径的中位数 49.35 px 的最近网格点 50 在平台之外。calib 逐子站处理，GS 先算，所以该 STOP 只是 GS 的结果，SOR 没有跑到。calib 目录 `construct_20261205T105518Z` 是空的；没有运行分类器，没有读任何分数。

### 2.2 诊断结果（`diag_20261205T111714Z`，`diag_report.json` 的 sha256 以 a6b3b7aa 开头；在 405 张图的 index 上，没有传排除清单；完整 sha 由实验管理填入：a6b3b7aa8d94a9496818afb577f9433adfc0bfd2b805ce1bdbba33bfb8628559）
- GS 和 SOR 的计数比中位数都随 r0 单调下降。GS：r0 = 35 时 1.35，50 时 1.19，60 时 1.13，70 时 1.03，75 时 0.95，80 时 0.85。SOR 几乎相同：50 时 1.20，70 时 1.014，75 时 0.93。
- 两个子站的平台（|median ratio − 1| 达到最小值的 r0）都只有 [70]。r0 = 70 时检出半径的中位数：GS 49.35，SOR 50.75（原图像素）。
- 图像尺寸：GS 197 张全部 4128 × 3096；SOR 208 张全部 3096 × 4128（竖拍）。

### 2.3 v3 加入 (b) 步的错误假设，及其依据
- v3（预注册 v3/v4 §3.2）加入 (b) 步（r0 = 检出半径中位数最近的网格点），其前提是“r0 决定裁剪的缩放（20/r0），裁剪尺寸因此影响分类器输入和 FPR，所以计数不够用”。**这个前提是错的。**
- 核对冻结的 `results_src/m5/vendor/e7_crop_v2.py`（sha 5432a2fe…）：
  - 第 41 行 `sc = 20.0/r0[s]`，第 42 行 `HoughCircles(..., minRadius=12, maxRadius=28)`：r0 只决定 Hough 检测时的缩放，因此只决定检测器接受的半径窗，换算到原图是 [0.6·r0, 1.4·r0]；
  - 第 43 行 `dets = [(c[0]/sc, c[1]/sc, c[2]/sc) ...]`：每个检出圆的半径在原图像素下取自圆自己（c[2]/sc）；
  - 第 62 行 `save((int(cx-r), int(cy-r), int(cx+r), int(cy+r)), "neg", j)` 和第 30 行（PAD = 5，第 7 行）：保存的裁剪用的是**每个检出圆自己的半径 r** 再加 PAD，**与 r0 无关**。
- 所以 r0 不影响裁剪的尺度，只影响检出什么（接受窗和计数）。(b) 步把“检出半径的中位数”当作应有的 r0，是把窗口参数当作裁剪尺度，没有依据；检出半径的中位数应当只作描述。

### 2.4 新规则（事先写定）
1. **r0 只用计数规则 (a)**：对每个子站，平台 = 所有使 |median_i(D_i/GT_i) − 1| 达到最小值（浮点数严格相等）的 r0，按升序排列；r0 = 平台中点（下标 (n − 1) // 2，个数为偶数时取较小者）。两个子站各自计算。按诊断结果，两个子站都是 70。**(b) 步取消。**
2. **合理性检查（STOP 条件）**：在所选 r0 下，对该子站全部校准图像的全部检出，检出半径（原图像素）的中位数必须落在接受窗 [0.6·r0, 1.4·r0]（含端点）之内，否则 STOP；r0 下没有任何检出也 STOP。r0 = 70 时窗口为 [42, 98]，诊断给出的中位数约 50，在窗口内。检查不改变 r0。
3. **报告**：检出半径的中位数、窗口、检出数，以及落在窗口下边界 1 个原图像素以内（半径 ≤ 0.6·r0 + 1）的检出比例（另报 1 个缩放像素以内的比例），写入 `calib_report.json`。
4. 3.3 的各项门槛（图像层 ratio ∈ [0.50, 1.50]、子站层排除 ≤ 10%、保留图像 ratio 中位数 ∈ [0.70, 1.15]、目视核对 ≥ 20/24）不变，在 r0 确定之后照原样评估。注意：诊断显示 r0 = 70 时 ratio 中位数约 1.03 / 1.014，在 [0.70, 1.15] 内。
5. 预注册 §3.2 的相应文字作废并改为上述 1 至 3。

### 2.5 影响与说明
- 裁剪的缩放不依赖 r0，所以放弃 (b) 步不改变裁剪的尺度，只是不再用半径去选 r0。半径窗检查保证所选 r0 与检出半径的量级一致（若检出半径逼近窗口边界，说明检测器被其接受窗截断，应当 STOP 而不是继续）。
- 这是 calib 阶段的 STOP，已按预注册规则触发并记入台账；本勘误是在 STOP 之后、读取任何分数之前，依据冻结代码的实际行为和诊断数据修正规则中的错误假设，不是为了得到某个结果而调整。这一点应在论文里照实写明。
- r0 的计数规则 (a) 本身（平台、中点）沿用 v4，没有新增自由参数；半径窗来自 e7 第 42 行的 minRadius / maxRadius。

## 第三部分：新旧文件
- 新脚本目录 `scripts_sudan_v3e3/`：相对 `scripts_sudan_v3e2/` 只有 `sudan_construct.py`（`select_r0` 改为计数平台中点加半径窗检查，删去 `refine_r0`，calib 报告增加窗口与下边界比例）、`test_sudan_construct.py`（取消 ±15% 测试，改为平台中点测试和半径窗 STOP 测试）、`run_sudan_vm.sh`（index 步增加 EXCLUDE_LIST、EXCLUDE_SHA）三个文件不同，其余逐字节相同。
- 诊断脚本：`scripts_sudan_diag_v1/`、`scripts_sudan_diag_v2/`。

## 附：新旧 sha 与 diff
（第一部分的文件对比 v3e1 → v3e2；第二部分的文件对比 v3e2 → v3e3。）
```
旧 028b9ac844d90f6ca4fdb9a7cf678e2fc115b911fa2afa4fc8f827d001f53ecb  scripts_sudan_v3e1/sudan_index.py
新 ea29926e743b3db290b07de67a5a5f3f1bc86cde1630dbf9f826f90fc519dd57  scripts_sudan_v3e2/sudan_index.py
旧 8987a097ec36120eb3dd063d5cdcb19bbe5acc17e7a55878042283d7938617b5  scripts_sudan_v3e1/test_sudan_index.py
新 8a355c7a18ad681a879f0571cdc4cb468c932851591a5ee324d926bf4761c6cf  scripts_sudan_v3e2/test_sudan_index.py
旧 c18e442157243d7fd3592cc32949848e6f724d5751aabe1ad1ae36d6d125e3bd  scripts_sudan_v3e2/sudan_construct.py
新 74bf97bbe409af7f18d6c2eeee8055afa8f91eea38f2b04cf0ae95aaebb90cfa  scripts_sudan_v3e3/sudan_construct.py
旧 594fb2e75b5cda0e81615255496c2f49b0b6b8dd1c3696091cf43f9379b395ee  scripts_sudan_v3e2/test_sudan_construct.py
新 985121624ca0c97699ad6b1752c8f935ba2ab430f25c47962f6bf9bbb84c23a8  scripts_sudan_v3e3/test_sudan_construct.py
旧 3d735660db88030a56aeb6baa31793b573b399986e94f829e595d7d86598fdbb  scripts_sudan_v3e2/run_sudan_vm.sh
新 f75e6a061a311841ee256b9ec82f054890b362e16f8f3759f977e66701bf7367  scripts_sudan_v3e3/run_sudan_vm.sh
```

### sudan_index.py（scripts_sudan_v3e1 → scripts_sudan_v3e2）
```diff
--- scripts_sudan_v3e1/sudan_index.py	2026-12-05 11:49:49
+++ scripts_sudan_v3e2/sudan_index.py	2026-12-05 12:12:39
@@ -1,5 +1,6 @@
 # P5a Sudan confirmation: step "index" (SPEC v2 section 1).  VM, CPU.  WRITTEN, NOT RUN.
 # Reads the two GT tables and the file list, writes index.csv (row order of the whole study), index_report.json, SHA256SUMS in a NEW <SUD>/index_<UTC>/.
+# (E2: --exclude_list / --exclude_sha: undecodable source images are removed with their GT row; 406 -> 405 asserted; patient counts unchanged.)
 # (E1: FETCH_LOG.tsv, SHA256SUMS, Thumbs.db and NOT_USED_* are ignored and counted; any other non-PNG file still stops.)
 # Reads image FILE BYTES only (sha256 of every PNG, prereg section 11 item 2); no pixel is decoded.  infected_count_gt is used for one assertion only.
 # Usage: python -I -B sudan_index.py --sud <DATA>/p5a_sudan_20261204T114455Z --out <DATA>/p5a_sudan_20261204T114455Z/index_<UTC>
@@ -27,9 +28,34 @@
     n_png: int = C.N_PNG
     n_thumbs: int = C.N_THUMBS
     n_cells: int = C.N_CELLS_GT
-    sites: dict = field(default_factory=lambda: dict(C.EXPECT_SITES))   # subsite -> (patients, images)
+    sites: dict = field(default_factory=lambda: dict(C.EXPECT_SITES))   # subsite -> (patients, images) BEFORE the exclusion list is applied
+    n_final: int = None          # images after the exclusion list (E2); None = n_png (no exclusion expected)
+    sites_final: dict = None     # subsite -> (patients, images) after the exclusion; None = sites
 
 
+def load_exclude(path, sha):
+    """Exclusion list (E2, undecodable source images): tsv with header png_relpath<TAB>reason; its sha256 must equal `sha`.  Returns [dict(png_relpath, reason)]."""
+    assert sha, "the exclusion list needs its sha256 (--exclude_sha)"
+    assert C.sha256_file(path) == sha, "exclusion list sha differs from --exclude_sha"
+    lines = [ln for ln in Path(path).read_text(encoding="utf-8-sig").splitlines() if ln.strip()]
+    assert lines and lines[0].split("\t")[:2] == ["png_relpath", "reason"], "exclusion list header must be png_relpath<TAB>reason"
+    out = []
+    for ln in lines[1:]:
+        f = ln.split("\t")
+        assert len(f) >= 2 and f[0].strip() and f[1].strip(), ("exclusion list line needs png_relpath and a non-empty reason", ln)
+        out.append(dict(png_relpath=f[0].strip(), reason=f[1].strip()))
+    assert len({e["png_relpath"] for e in out}) == len(out), "duplicate path in the exclusion list"
+    return out
+
+
+def match_exclusion(rows, entry):
+    """Exact png_relpath, or a UNIQUE path suffix (e.g. 'SOR/0010b_1/x.png' for 'stageB2/SOR/0010b_1/x.png')."""
+    p = entry["png_relpath"]
+    hit = [r for r in rows if r["png_relpath"] == p] or [r for r in rows if r["png_relpath"].endswith("/" + p)]
+    assert len(hit) == 1, ("exclusion entry does not match exactly one image", p, len(hit))
+    return hit[0]
+
+
 def resolve_col(headers, candidates, override, what):
     """Case-insensitive column lookup.  Exactly one header must match; otherwise fail and show the headers (the manager then passes --col_*)."""
     norm = {h.strip().lower(): h for h in headers}
@@ -162,7 +188,7 @@
     return len(listed)
 
 
-def build_index(sud, *, expect=None, pins="real", sums_path=None, key_mode="stem", cols=None):
+def build_index(sud, *, expect=None, pins="real", sums_path=None, key_mode="stem", cols=None, exclude=None):
     """Returns (rows, report).  pins='real' asserts the pinned shas; pins=None skips them (unit tests on synthetic trees only)."""
     expect = expect or Expect()
     sud = Path(sud)
@@ -210,13 +236,33 @@
     assert len({r["field_id"] for r in rows}) == len(rows), "duplicate field_id"
     assert len({(r["subsite"], r["patient_id"], r["name"]) for r in rows}) == len(rows), "duplicate file name within a patient"
     assert len({r["png_relpath"] for r in rows}) == len(rows), "duplicate relative path"
+
+    # E2: images whose source file cannot be decoded are excluded together with their own GT row (per image).  The criterion depends on the pixel file only (never on GT counts or scores).
+    n_before, cells_before = len(rows), sum(r["cell_count_gt"] for r in rows)
+    excluded = []
+    if exclude:
+        drop = {}
+        for e in exclude:
+            r = match_exclusion(rows, e)
+            drop[r["png_relpath"]] = e["reason"]
+        rows_all = rows
+        rows = [r for r in rows_all if r["png_relpath"] not in drop]
+        assert len(rows) == len(rows_all) - len(drop), "exclusion bookkeeping"
+        for r in rows_all:
+            if r["png_relpath"] in drop:
+                excluded.append(dict(png_relpath=r["png_relpath"], field_id=r["field_id"], subsite=r["subsite"], patient_id=r["patient_id"], cell_count_gt=r["cell_count_gt"], reason=drop[r["png_relpath"]],
+                                     patient_images_remaining=sum(1 for q in rows if q["patient_id"] == r["patient_id"])))
+        assert all(x["patient_images_remaining"] >= 1 for x in excluded), "an exclusion removes the last image of a patient"
+    n_final = expect.n_final if expect.n_final is not None else expect.n_png
+    sites_final = expect.sites_final if expect.sites_final is not None else expect.sites
+    assert len(rows) == n_final, ("images after the exclusion", len(rows), n_final)
 
     pat_sites = {}
     for r in rows:
         pat_sites.setdefault(r["patient_id"], set()).add(r["subsite"])
     assert all(len(v) == 1 for v in pat_sites.values()), ("a patient appears in two subsites", [p for p, v in pat_sites.items() if len(v) > 1][:5])
     per_site = {}
-    for s, (npat, nimg) in expect.sites.items():
+    for s, (npat, nimg) in sites_final.items():
         rs = [r for r in rows if r["subsite"] == s]
         per_site[s] = dict(patients=len({r["patient_id"] for r in rs}), images=len(rs), cells_gt=sum(r["cell_count_gt"] for r in rs))
         assert (per_site[s]["patients"], per_site[s]["images"]) == (npat, nimg), ("subsite patients / images", s, per_site[s], (npat, nimg))
@@ -230,7 +276,9 @@
     dist = {s: dict(sorted(Counter(Counter(r["patient_id"] for r in rows if r["subsite"] == s).values()).items())) for s in per_site}
     report = dict(stage="index", n_png=len(rows), n_thumbs_dropped=n_thumbs, ignored_files_by_class=ignored, n_gt_rows=len(allgt), gt_cells_total=sum(g["cells"] for g in allgt), per_site=per_site,
                   images_per_patient_distribution=dist, patient_source=C.PATIENT_SOURCE, patient_col=C.PATIENT_COL, patient_re=C.PATIENT_RE, image_key_mode=key_mode,
-                  gt_sha256=gt_sha, png_sums_lines_verified=n_sums, png_sums_pin=(C.PIN_PNG_SUMS if pins is not None else None), pins_asserted=pins is not None)
+                  gt_sha256=gt_sha, png_sums_lines_verified=n_sums, png_sums_pin=(C.PIN_PNG_SUMS if pins is not None else None), pins_asserted=pins is not None,
+                  n_png_before_exclusion=n_before, gt_cells_total_before_exclusion=cells_before, n_excluded=len(excluded), excluded_images=excluded,
+                  gt_cells_total_after_exclusion=sum(r["cell_count_gt"] for r in rows), n_gt_rows_after_exclusion=len(rows))
     return rows, report
 
 
@@ -256,13 +304,19 @@
     ap.add_argument("--ledger", default=None, help="default <sud>/LEDGER_sudan.tsv")
     ap.add_argument("--png_sums", default=None)
     ap.add_argument("--key_mode", default="stem", choices=KEY_MODES)
+    ap.add_argument("--exclude_list", required=True, help="tsv png_relpath<TAB>reason of undecodable source images (erratum E2)")
+    ap.add_argument("--exclude_sha", required=True, help="sha256 of the exclusion list")
     for k in ("image", "patient", "cells", "infected"):
         ap.add_argument("--col_" + k, default=None)
     a = ap.parse_args(argv)
     out = C.check_out_name(a.out, "index")
     C.require_ledger_open(a.ledger or str(Path(a.sud) / "LEDGER_sudan.tsv"), "index")    # before any file of the study is read
     cols = dict(image=a.col_image, patient=a.col_patient, cells=a.col_cells, infected=a.col_infected)
-    rows, report = build_index(a.sud, pins="real", sums_path=a.png_sums, key_mode=a.key_mode, cols=cols)
+    exclude = load_exclude(a.exclude_list, a.exclude_sha)
+    exp = Expect(n_final=C.N_PNG - len(exclude), sites_final={"GS": C.EXPECT_SITES["GS"], "SOR": (C.EXPECT_SITES["SOR"][0], C.EXPECT_SITES["SOR"][1] - 1)})
+    assert len(exclude) == 1 and exp.n_final == 405, "E2 expects exactly one excluded image (SOR: 209 -> 208) and 405 images in total"
+    rows, report = build_index(a.sud, expect=exp, pins="real", sums_path=a.png_sums, key_mode=a.key_mode, cols=cols, exclude=exclude)
+    assert all(x["subsite"] == "SOR" for x in report["excluded_images"]), "E2 expects the excluded image to be in SOR"
     write_index(out, rows, report)
     print("written", out)
     print("index.csv sha256", C.sha256_file(out / "index.csv"))
```

### test_sudan_index.py（scripts_sudan_v3e1 → scripts_sudan_v3e2）
```diff
--- scripts_sudan_v3e1/test_sudan_index.py	2026-12-05 11:50:09
+++ scripts_sudan_v3e2/test_sudan_index.py	2026-12-05 12:13:07
@@ -190,9 +190,98 @@
             I.write_index(out, rows, rep)
         # main() refuses before reading anything when the ledger has no open 'index' line
         with self.assertRaises(C.LedgerError):
-            I.main(["--sud", str(root), "--out", str(root / "index_20261204T120001Z")])
+            I.main(["--sud", str(root), "--out", str(root / "index_20261204T120001Z"), "--exclude_list", str(root / "ex.tsv"), "--exclude_sha", "0" * 64])
         self.assertFalse((root / "index_20261204T120001Z").exists())
 
 
+EX_EXPECT = I.Expect(n_png=6, n_thumbs=2, n_cells=60, sites={"GS": (2, 3), "SOR": (2, 3)}, n_final=5, sites_final={"GS": (2, 3), "SOR": (2, 2)})
+
+
+def write_ex(path, lines, header="png_relpath\treason"):
+    Path(path).write_text("\n".join([header] + lines) + "\n", encoding="utf-8")
+    return C.sha256_file(path)
+
+
+class TestExclusionE2(unittest.TestCase):
+    """Erratum E2: an undecodable source image is excluded together with its own GT row; 6 -> 5 here (406 -> 405 for real), patient counts unchanged."""
+    def setUp(self):
+        self.tmp = Path(tempfile.mkdtemp())
+        self.root = make_tree(self.tmp / "t")
+        self.rel = "stageB2/SOR/s1_1/s1_b.png"
+
+    def _ex(self, lines, **kw):
+        p = self.tmp / "ex.tsv"
+        if p.exists():
+            p.unlink()
+        sha = write_ex(p, lines, **kw)
+        return I.load_exclude(p, sha)
+
+    def test_exclusion_removes_the_image_and_its_gt_row(self):
+        rows, rep = I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=self._ex([f"{self.rel}\tPIL: image file is truncated"]))
+        self.assertEqual(len(rows), 5)
+        self.assertNotIn("s1_b", " ".join(r["field_id"] for r in rows))
+        self.assertEqual(rep["n_png_before_exclusion"], 6)
+        self.assertEqual(rep["n_excluded"], 1)
+        ex = rep["excluded_images"][0]
+        self.assertEqual((ex["subsite"], ex["patient_id"], ex["patient_images_remaining"], ex["cell_count_gt"]), ("SOR", "s1", 1, 10))
+        self.assertEqual(rep["gt_cells_total_before_exclusion"], 60)
+        self.assertEqual(rep["gt_cells_total_after_exclusion"], 50)
+        self.assertEqual(rep["per_site"]["SOR"], dict(patients=2, images=2, cells_gt=20))
+        self.assertEqual([r["row"] for r in rows], list(range(5)))
+
+    def test_suffix_path_without_the_stage_folder_is_accepted(self):
+        rows, rep = I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=self._ex(["SOR/s1_1/s1_b.png\tcorrupt"]))
+        self.assertEqual(rep["excluded_images"][0]["png_relpath"], self.rel)
+
+    def test_png_sums_still_cover_all_images_including_the_excluded_one(self):
+        rows0, _ = I.build_index(self.root, expect=EXPECT, pins=None)
+        sums = self.root / "SHA256SUMS_all.txt"
+        sums.write_text("".join(f"{r['png_sha256']}  {r['png_relpath']}\n" for r in rows0))
+        _, rep = I.build_index(self.root, expect=EX_EXPECT, pins=None, sums_path=sums, exclude=self._ex([f"{self.rel}\tx"]))
+        self.assertEqual(rep["png_sums_lines_verified"], 6)
+
+    def test_unknown_entry_stops(self):
+        with self.assertRaises(AssertionError):
+            I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=self._ex(["stageB2/SOR/s1_1/nope.png	x"]))
+
+    def test_wrong_final_count_stops(self):
+        with self.assertRaises(AssertionError):                                 # nothing excluded but 5 expected
+            I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=None)
+        with self.assertRaises(AssertionError):                                 # two excluded but 5 expected
+            I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=self._ex([f"{self.rel}\tx", "stageB/GS/g1_1/g1_a.png\tx"]))
+
+    def test_removing_a_whole_patient_stops(self):
+        with self.assertRaises(AssertionError):                                 # s2 has one image only: patient count would change
+            I.build_index(self.root, expect=EX_EXPECT, pins=None, exclude=self._ex(["stageB2/SOR/s2_1/s2_a.png\tx"]))
+
+    def test_list_sha_header_reason_duplicates(self):
+        p = self.tmp / "ex2.tsv"
+        sha = write_ex(p, [f"{self.rel}\tx"])
+        with self.assertRaises(AssertionError):
+            I.load_exclude(p, "0" * 64)
+        with self.assertRaises(AssertionError):
+            I.load_exclude(p, "")
+        p3 = self.tmp / "ex3.tsv"
+        with self.assertRaises(AssertionError):
+            I.load_exclude(p3, write_ex(p3, [f"{self.rel}\tx"], header="path\treason"))
+        p4 = self.tmp / "ex4.tsv"
+        with self.assertRaises(AssertionError):
+            I.load_exclude(p4, write_ex(p4, [f"{self.rel}\t "]))
+        p5 = self.tmp / "ex5.tsv"
+        with self.assertRaises(AssertionError):
+            I.load_exclude(p5, write_ex(p5, [f"{self.rel}\ta", f"{self.rel}\tb"]))
+        self.assertEqual(I.load_exclude(p, sha)[0]["reason"], "x")
+
+    def test_main_checks_the_list_sha_after_the_ledger(self):
+        led = self.root / "LEDGER_sudan.tsv"
+        led.write_text("t\tindex\t开始\tx\n", encoding="utf-8")
+        p = self.root / "ex.tsv"
+        write_ex(p, [f"{self.rel}\tx"])
+        out = self.root / "index_20261204T130000Z"
+        with self.assertRaises(AssertionError):
+            I.main(["--sud", str(self.root), "--out", str(out), "--exclude_list", str(p), "--exclude_sha", "0" * 64])
+        self.assertFalse(out.exists())
+
+
 if __name__ == "__main__":
     unittest.main()
```

### sudan_construct.py（scripts_sudan_v3e2 → scripts_sudan_v3e3）
```diff
--- scripts_sudan_v3e2/sudan_construct.py	2026-12-05 12:12:15
+++ scripts_sudan_v3e3/sudan_construct.py	2026-12-05 12:24:13
@@ -1,6 +1,6 @@
 # P5a Sudan confirmation: step "construct" (SPEC v2 section 2).  VM, CPU.  WRITTEN, NOT RUN.  Does not import torch and loads no classifier.
 # Stages (each is a separate invocation with its own ledger step and its own NEW directory <SUD>/construct_<UTC>/):
-#   calib    r0 grid 30..140 step 5 on ALL images of each subsite; only the detection count D_i; r0 in two steps (prereg v4 3.2): (a) plateau = all r0 minimising |median(D_i/GT_i) - 1|; (b) detections at the plateau midpoint -> r0 = grid point nearest to the median detected radius; outside the plateau -> STOP.
+#   calib    r0 grid 30..140 step 5 on ALL images of each subsite; only the detection count D_i; r0 = middle of the count plateau (all r0 minimising |median(D_i/GT_i) - 1|); sanity check: the median detected radius at r0 must lie in [0.6 r0, 1.4 r0], else STOP (erratum E2 part 2).
 #            GT_i = cell_count_gt only.  No crop is written.  Output calib_report.json.
 #   montage  24 detections per subsite (default_rng([20261204, 1 if GS else 2])) drawn on the original image with a green circle, no score.  Output montage_{GS,SOR}.png.
 #   full     writes crops and manifest.csv only if every gate holds for a subsite (calib sha, excluded <= 10%, ratio median in [0.70, 1.15], --visual_ok).
@@ -114,26 +114,36 @@
     return plateau[(len(plateau) - 1) // 2]
 
 
-def refine_r0(plateau, radii, grid=R0_GRID):
-    """Step (b): radii = radii (original pixels, the third element of every kept e7 detection) of ALL calibration detections made at plateau_mid(plateau).
-    r0 = the grid point nearest to median(radii) (a tie between two grid points goes to the smaller).  If that grid point is not in the plateau: STOP (R0Stop).
-    Returns (r0, median radius)."""
+WINDOW_LO, WINDOW_HI = 0.6, 1.4      # e7 accepts Hough radii 12..28 after scaling by 20/r0, i.e. 0.6 r0 .. 1.4 r0 in original pixels (e7 lines 41-42)
+
+
+def radius_window(r0):
+    return WINDOW_LO * r0, WINDOW_HI * r0
+
+
+def check_radius_window(r0, radii):
+    """Pre-registered sanity check (erratum E2, part 2): the median detected radius at the chosen r0 must lie inside the acceptance window [0.6 r0, 1.4 r0] (inclusive); otherwise
+    STOP (R0Stop).  Also reports the share of detections within 1 original pixel of the lower boundary (and within 1 scaled pixel).  The median is DESCRIPTION plus this check only:
+    it never changes r0."""
     radii = np.asarray(radii, float)
     if len(radii) == 0:
-        raise R0Stop("no detection at the plateau midpoint: radius cannot be measured")
+        raise R0Stop("no detection at the chosen r0: the radius check cannot be made")
+    lo, hi = radius_window(r0)
     med = float(np.median(radii))
-    r0 = min(sorted(grid), key=lambda g: (abs(g - med), g))
-    if r0 not in plateau:
-        raise R0Stop(("median detected radius maps to a grid point outside the count plateau", r0, med, plateau))
-    return r0, med
+    info = dict(window=[lo, hi], median_radius=med, n_detections=int(len(radii)), share_within_1px_of_lower_boundary=float(np.mean(radii <= lo + 1.0)),
+                share_within_1_scaled_px_of_lower_boundary=float(np.mean(radii <= lo + r0 / 20.0)))
+    if not (lo <= med <= hi):
+        raise R0Stop(("median detected radius outside the acceptance window", r0, med, lo, hi))
+    return info
 
 
 def select_r0(D_by_r0, gts, radii_fn, grid=R0_GRID):
-    """Both steps.  radii_fn(r0) -> list of detection radii of all calibration images at that r0 (called once, at the plateau midpoint)."""
+    """Erratum E2 part 2.  r0 = middle of the count plateau (rule (a) only; in v3 the radius step (b) is removed).  radii_fn(r0) -> radii (original px) of all calibration detections at r0
+    (called once, at the chosen r0), used for the window check only.  Returns dict(r0, plateau, plateau_mid, statistic, + the check_radius_window info)."""
     plateau, stat = plateau_r0(D_by_r0, gts, grid)
     mid = plateau_mid(plateau)
-    r0, med = refine_r0(plateau, radii_fn(mid), grid)
-    return dict(r0=r0, plateau=plateau, plateau_mid=mid, median_radius=med, statistic=stat)
+    info = check_radius_window(mid, radii_fn(mid))
+    return dict(r0=mid, plateau=plateau, plateau_mid=mid, statistic=stat, **info)
 
 
 def ratio_keep(D, gt):
@@ -230,7 +240,8 @@
                 det = pool.map(_detect_work, [(Path(a.sud) / r["png_relpath"], r0) for r in rs], chunksize=2)
             return [rad for d in det for (_cx, _cy, rad) in d[0]]
         res = select_r0(D_by_r0, gts, radii_fn)
-        rep["per_subsite"][s] = dict(n_images=len(rs), r0=res["r0"], plateau=res["plateau"], plateau_mid=res["plateau_mid"], median_detected_radius=res["median_radius"],
+        rep["per_subsite"][s] = dict(n_images=len(rs), r0=res["r0"], plateau=res["plateau"], plateau_mid=res["plateau_mid"], median_detected_radius=res["median_radius"], radius_window=res["window"], n_detections_at_r0=res["n_detections"],
+                                     share_within_1px_of_lower_boundary=res["share_within_1px_of_lower_boundary"], share_within_1_scaled_px_of_lower_boundary=res["share_within_1_scaled_px_of_lower_boundary"],
                                      abs_median_ratio_minus_1={str(k): v for k, v in res["statistic"].items()},
                                      D_by_r0={str(k): v for k, v in D_by_r0.items()}, gt=gts, field_id=[r["field_id"] for r in rs])
     rep["script_sha256"] = C.sha256_file(__file__); rep["common_sha256"] = C.sha256_file(C.HERE / "sudan_common.py")
```

### test_sudan_construct.py（scripts_sudan_v3e2 → scripts_sudan_v3e3）
```diff
--- scripts_sudan_v3e2/test_sudan_construct.py	2026-12-05 12:12:15
+++ scripts_sudan_v3e3/test_sudan_construct.py	2026-12-05 12:24:13
@@ -53,7 +53,7 @@
 
 
 class TestCalibRule(unittest.TestCase):
-    """prereg v4 3.2.  (a) plateau = all r0 with the minimal |median(D_i/GT_i) - 1|; (b) r0 = grid point nearest to the median detected radius at the plateau midpoint; outside the plateau -> STOP."""
+    """Erratum E2 part 2: r0 = middle of the plateau of all r0 with the minimal |median(D_i/GT_i) - 1|; the median detected radius only feeds the window sanity check."""
     def test_plateau_is_all_minimisers_sorted(self):
         D = {r0: ([100] if 50 <= r0 <= 65 else [10]) for r0 in K.R0_GRID}
         plateau, stat = K.plateau_r0(D, [100])
@@ -77,64 +77,81 @@
         D = {r0: [100, 100, 1000] for r0 in K.R0_GRID}
         self.assertTrue(all(v == 0.0 for v in K.plateau_r0(D, [100, 100, 100])[1].values()))
 
-    def test_refine_takes_the_nearest_grid_point_inside_the_plateau(self):
-        plateau = [40, 45, 50, 55, 60, 65, 70]
-        r0, med = K.refine_r0(plateau, [58.0, 61.0, 60.0, 59.0, 62.0])
-        self.assertEqual((r0, med), (60, 60.0))
-        self.assertEqual(K.refine_r0(plateau, [62.5])[0], 60)      # exactly between 60 and 65 -> the smaller
-        self.assertEqual(K.refine_r0(plateau, [62.6])[0], 65)
+    def test_window_check_inside(self):
+        info = K.check_radius_window(70, [49.0, 50.0, 51.0, 41.5])
+        self.assertEqual(info["window"], [42.0, 98.0])
+        self.assertEqual(info["median_radius"], 49.5)
+        self.assertAlmostEqual(info["share_within_1px_of_lower_boundary"], 0.25)        # 41.5 <= 42 + 1
+        self.assertEqual(info["n_detections"], 4)
 
-    def test_refine_stops_outside_the_plateau(self):
+    def test_window_check_boundaries_are_inclusive(self):
+        lo, hi = K.radius_window(70)
+        K.check_radius_window(70, [lo])
+        K.check_radius_window(70, [hi])
         with self.assertRaises(K.R0Stop):
-            K.refine_r0([40, 45, 50], [90.0, 92.0, 88.0])             # radius says r0 = 90, plateau ends at 50
+            K.check_radius_window(70, [lo - 0.01])
         with self.assertRaises(K.R0Stop):
-            K.refine_r0([40, 45, 50], [])                              # nothing detected
+            K.check_radius_window(70, [hi + 0.01])
+
+    def test_window_check_stops_without_detections(self):
+        with self.assertRaises(K.R0Stop):
+            K.check_radius_window(70, [])
         self.assertTrue(issubclass(K.R0Stop, AssertionError))
 
-    def test_select_r0_calls_the_radius_step_once_at_the_midpoint(self):
-        D = {r0: ([100] if 40 <= r0 <= 100 else [10]) for r0 in K.R0_GRID}
+    def test_select_r0_is_the_plateau_midpoint_and_the_radius_never_moves_it(self):
+        D = {r0: ([100] if r0 == 70 else [10]) for r0 in K.R0_GRID}                 # the real-data shape: plateau [70]
         seen = []
-        res = K.select_r0(D, [100], lambda r0: (seen.append(r0), [60.0] * 5)[1])
-        self.assertEqual(seen, [K.plateau_mid(res["plateau"])])
-        self.assertEqual(res["r0"], 60)
+        res = K.select_r0(D, [100], lambda r0: (seen.append(r0), [49.35] * 5)[1])
+        self.assertEqual((res["r0"], res["plateau"], seen), (70, [70], [70]))
+        D2 = {r0: ([100] if 40 <= r0 <= 100 else [10]) for r0 in K.R0_GRID}        # wide plateau 40..100 (13 points) -> middle = 70
+        res2 = K.select_r0(D2, [100], lambda r0: [60.0] * 5)
+        self.assertEqual(res2["r0"], 70)
+
+    def test_select_r0_stops_when_the_median_radius_is_outside_the_window(self):
+        D = {r0: ([100] if r0 == 70 else [10]) for r0 in K.R0_GRID}
         with self.assertRaises(K.R0Stop):
-            K.select_r0(D, [100], lambda r0: [140.0] * 5)
+            K.select_r0(D, [100], lambda r0: [30.0] * 5)                            # window [42, 98]
+        with self.assertRaises(K.R0Stop):
+            K.select_r0(D, [100], lambda r0: [120.0] * 5)
 
+    def test_refine_step_is_gone(self):
+        self.assertFalse(hasattr(K, "refine_r0"))
 
+
 class TestCalibSynthetic(unittest.TestCase):
-    """SPEC smoke 3 (v3): count plateau on a circular-field image, then the median detected radius at the plateau midpoint decides r0.  The e7 detector accepts radii 12..28 px after
-    scaling by 20/r0, so the COUNT alone is flat over a wide r0 range (measured on the VM: counts equal 39 for r0 = 40..100 at true radius 60); the radius step breaks that tie."""
+    """SPEC smoke 3 (v3e3): on a circular-field image of known cell radius, r0 is the middle of the count plateau (no radius step) and the window check passes.
+    The detected radius is described and checked against [0.6 r0, 1.4 r0]; it does not choose r0 (the crop scale does not depend on r0: e7 saves each detection with its own radius)."""
     @classmethod
     def setUpClass(cls):
         cls.r_true = 60
         cls.img, cls.gt = synth_field(cls.r_true)
         cls.D = {r0: [len(K.detect(cls.img, r0)[0])] for r0 in K.R0_GRID}
-        cls.plateau, cls.stat = K.plateau_r0(cls.D, [cls.gt])
-        cls.mid = K.plateau_mid(cls.plateau)
-        cls.radii = [r for _cx, _cy, r in K.detect(cls.img, cls.mid)[0]]
+        cls.res = K.select_r0(cls.D, [cls.gt], lambda r0: [r for _cx, _cy, r in K.detect(cls.img, r0)[0]])
 
-    def test_detector_returns_radii_in_original_pixels(self):
-        kept, _ = K.detect(self.img, self.mid)
-        self.assertTrue(all(len(k) == 3 for k in kept))       # (cx, cy, r) of e7 line 61, r = c[2]/sc
-        self.assertGreater(len(self.radii), 0)
+    def test_r0_is_the_plateau_midpoint(self):
+        res = self.res
+        self.assertEqual(res["r0"], K.plateau_mid(res["plateau"]))
+        self.assertIn(res["r0"], res["plateau"])
+        self.assertEqual(res["plateau"], sorted(res["plateau"]))
 
+    def test_detector_returns_radii_in_original_pixels_inside_the_window(self):
+        kept, _ = K.detect(self.img, self.res["r0"])
+        self.assertTrue(all(len(k) == 3 for k in kept))
+        lo, hi = K.radius_window(self.res["r0"])
+        self.assertTrue(lo <= self.res["median_radius"] <= hi)
+        self.assertTrue(all(lo - 1e-6 <= k[2] <= hi + 1e-6 for k in kept), "every kept radius lies in the e7 acceptance window")
+        self.assertTrue(40 < self.res["median_radius"] < 80)                         # the synthetic cells have radius 60
+
     def test_detector_finds_the_cells_at_the_true_scale(self):
         D60 = len(K.detect(self.img, 60)[0])
         self.assertGreaterEqual(D60, 0.8 * self.gt)
         self.assertLessEqual(D60, 1.2 * self.gt)
 
-    def test_selected_r0_within_15_percent_of_true_radius(self):
-        res = K.select_r0(self.D, [self.gt], lambda r0: [r for _cx, _cy, r in K.detect(self.img, r0)[0]])
-        self.assertLessEqual(abs(res["r0"] - self.r_true) / self.r_true, 0.15, (res["r0"], res["median_radius"], self.plateau))
-        self.assertIn(res["r0"], self.plateau)
-
-    def test_stop_when_the_radius_falls_outside_the_plateau(self):
-        # a plateau that excludes the true scale: the measured radius (about 60) maps outside it -> STOP
-        short = [r0 for r0 in self.plateau if r0 >= 85] or [self.plateau[-1]]
-        if self.r_true in short:
-            self.skipTest("plateau reaches the true radius")
+    def test_stop_when_the_window_check_fails(self):
         with self.assertRaises(K.R0Stop):
-            K.refine_r0(short, self.radii)
+            K.select_r0(self.D, [self.gt], lambda r0: [0.3 * r0] * 10)               # below 0.6 r0
+        with self.assertRaises(K.R0Stop):
+            K.check_radius_window(self.res["r0"], [r * 3 for _cx, _cy, r in K.detect(self.img, self.res["r0"])[0]])
 
     def test_kept_detections_are_circles_inside_the_field(self):
         kept, n_raw = K.detect(self.img, 60)
```

### run_sudan_vm.sh（scripts_sudan_v3e2 → scripts_sudan_v3e3）
```diff
--- scripts_sudan_v3e2/run_sudan_vm.sh	2026-12-05 12:12:15
+++ scripts_sudan_v3e3/run_sudan_vm.sh	2026-12-05 12:24:13
@@ -2,7 +2,7 @@
 # P5a Sudan confirmation: VM wrapper (SPEC v2 section 5).  WRITTEN, NOT RUN.
 # Usage: run_sudan_vm.sh <index|construct-calib|construct-montage|construct-full|infer|eval>
 # Step inputs come from the environment (all required for the step that needs them):
-#   index              : (none)
+#   index              : EXCLUDE_LIST EXCLUDE_SHA   (tsv of undecodable images, erratum E2, and its sha256)
 #   construct-calib    : INDEX_DIR INDEX_SHA
 #   construct-montage  : INDEX_DIR INDEX_SHA CALIB_REPORT CALIB_SHA
 #   construct-full     : INDEX_DIR INDEX_SHA CALIB_REPORT CALIB_SHA VISUAL_OK        (e.g. VISUAL_OK=GS,SOR)
@@ -43,7 +43,8 @@
 need() { for v in "$@"; do [ -n "${!v:-}" ] || fail "environment variable $v is required for $STEP"; done; }
 case "$STEP" in
   index)
-    OUT="$SUD/index_$UTC"; SCRIPT=sudan_index.py; ARGS=(--sud "$SUD" --out "$OUT" --ledger "$LEDGER");;
+    need EXCLUDE_LIST EXCLUDE_SHA; OUT="$SUD/index_$UTC"; SCRIPT=sudan_index.py
+    ARGS=(--sud "$SUD" --out "$OUT" --ledger "$LEDGER" --exclude_list "$EXCLUDE_LIST" --exclude_sha "$EXCLUDE_SHA");;
   construct-calib)
     need INDEX_DIR INDEX_SHA; OUT="$SUD/construct_$UTC"; SCRIPT=sudan_construct.py
     ARGS=(--stage calib --sud "$SUD" --index_dir "$INDEX_DIR" --index_sha "$INDEX_SHA" --out "$OUT" --root "$FROZEN_ROOT" --ledger "$LEDGER");;
```
