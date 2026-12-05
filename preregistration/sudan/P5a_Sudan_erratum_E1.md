# P5a 苏丹站 勘误 E1：index 步的文件过滤（技术失败，未读取任何数据）

- **写成时间**：2026-12-05T10:50Z（`date -u`）。**发现时间**：2026-12-05T10:48:15Z（index 启动后立即失败；实验管理 10:49Z 在日志中发现）。
- **对象**：已封存的 `P5a_Sudan_confirmation_prereg_SEALED_v4.md`（sha 67845197）所对应的脚本 `scripts_sudan_v3/sudan_index.py`。

## 1. 技术原因
`sudan_index.list_images` 对 stageB、stageB2 下除 Thumbs.db 和 NOT_USED_* 之外的每个文件都断言“必须是 PNG”。VM 上这两个目录里还有另外几类非图像文件，断言在 `stageB/FETCH_LOG.tsv` 处触发。实测的非图像文件：2 个 `FETCH_LOG.tsv`、1 个 `SHA256SUMS`、22 个 `Thumbs.db`；另有一个文件名以 `NOT_USED_partial_` 开头的 `.png`（此前下载中断留下的残缺文件，原本就应被 `NOT_USED_` 规则忽略）。

## 2. 发生时点
断言在 `list_images` 里触发，早于下列所有操作，所以：没有读取任何 GT 计数（`cell_count_gt` 只在断言之后参与核对和排序）、没有读取任何图像字节或像素、没有打分；没有写出任何输出目录；不算一次读取（预注册 §8.5 第一条：输出目录创建之前的断言失败不算读取）。台账中应记为技术失败，换新目录重来。

## 3. 改动（只改 index 的文件过滤和计数）
- `list_images` 只收文件名不以 `NOT_USED_` 开头的 `*.png`；明确忽略并**分类计数**：`FETCH_LOG.tsv`、`SHA256SUMS`、`Thumbs.db`，以及一切 `NOT_USED_*`（文件，或 `NOT_USED_` 目录下的全部文件）。其他任何文件仍然 STOP。`Thumbs.db` 仍须恰为 22。
- 计数写进 `index_report.json` 的新字段 `ignored_files_by_class`（原字段 `n_thumbs_dropped` 保留）。
- 收到的 png 数量须恰为 406（原断言），并且全部出现在 `SHA256SUMS_406_png_preseal.txt`（pin 65cda828）里，且逐个 sha 相等（原 `check_png_sums`，集合必须相等，所以任何不在其中的 png 都会 STOP）。
- **判定规则、常数、GT 核对、病人解析、排序、随机流等没有任何改变。** 其他所有脚本逐字节不变（已用 `cmp` 对 `scripts_sudan_v3/` 核对：只有下面两个文件不同）。

## 4. 测试（`test_sudan_index.py`）
新增：`test_E1_known_non_image_files_are_ignored_and_counted`（合成目录里放 FETCH_LOG.tsv×2、SHA256SUMS、Thumbs.db、`NOT_USED_partial_*.png`、NOT_USED_ 目录；只收真实图像，各类计数正确）；`test_E1_unknown_file_stops`（notes.txt、.jpg、`Thumbs.DB`、`FETCH_LOG.tsv.bak`、`readme` 各一例，均 STOP）；`test_E1_png_must_be_in_the_sums_file`（sums 少一行则 STOP）。未运行。

## 5. 新旧 sha
```
旧 ab0f040c4664e410dabc6e682b0cd8a253fd856703ae8b95fa8d055b8aab1be3  scripts_sudan_v3/sudan_index.py
新 028b9ac844d90f6ca4fdb9a7cf678e2fc115b911fa2afa4fc8f827d001f53ecb  scripts_sudan_v3e1/sudan_index.py
旧 d7be46c1943ee242092e9c62b8b1a97a7d6b101074aa68dec45f7eae8c66a0a1  scripts_sudan_v3/test_sudan_index.py
新 8987a097ec36120eb3dd063d5cdcb19bbe5acc17e7a55878042283d7938617b5  scripts_sudan_v3e1/test_sudan_index.py
```
按 SPEC §6 / 预注册 §8.5，改动需附 diff 并交复审后才能重跑。

## 6. diff：sudan_index.py（diff -u 旧 新）
```diff
--- scripts_sudan_v3/sudan_index.py	2026-12-05 11:14:37
+++ scripts_sudan_v3e1/sudan_index.py	2026-12-05 11:49:49
@@ -1,5 +1,6 @@
 # P5a Sudan confirmation: step "index" (SPEC v2 section 1).  VM, CPU.  WRITTEN, NOT RUN.
 # Reads the two GT tables and the file list, writes index.csv (row order of the whole study), index_report.json, SHA256SUMS in a NEW <SUD>/index_<UTC>/.
+# (E1: FETCH_LOG.tsv, SHA256SUMS, Thumbs.db and NOT_USED_* are ignored and counted; any other non-PNG file still stops.)
 # Reads image FILE BYTES only (sha256 of every PNG, prereg section 11 item 2); no pixel is decoded.  infected_count_gt is used for one assertion only.
 # Usage: python -I -B sudan_index.py --sud <DATA>/p5a_sudan_20261204T114455Z --out <DATA>/p5a_sudan_20261204T114455Z/index_<UTC>
 import os
@@ -76,28 +77,41 @@
     return out
 
 
+IGNORED_NAMES = ("FETCH_LOG.tsv", "SHA256SUMS", "Thumbs.db")     # known non-image files of the download folders (erratum E1)
+
+
 def list_images(sud, n_thumbs_expected):
-    """stageB + stageB2: *.png only.  Thumbs.db are counted (exactly n_thumbs_expected) and dropped; NOT_USED_* names are ignored."""
+    """stageB + stageB2.  Collected: *.png whose name does not start with NOT_USED_.  Ignored and COUNTED per class: FETCH_LOG.tsv, SHA256SUMS, Thumbs.db, and anything named NOT_USED_*
+    (file, or everything below a NOT_USED_ directory).  Any OTHER file stops the run.  Thumbs.db must number exactly n_thumbs_expected.  Returns (pngs, ignored_counts)."""
     sud = Path(sud)
-    pngs, thumbs = [], 0
+    pngs = []
+    ignored = {n: 0 for n in IGNORED_NAMES}
+    ignored["NOT_USED_*"] = 0
     for top in ("stageB", "stageB2"):
         base = sud / top
         assert base.is_dir(), ("missing directory", str(base))
         for dp, dns, fns in os.walk(base, followlinks=False):
-            dns[:] = sorted(d for d in dns if not d.startswith("NOT_USED_"))
+            keep_dirs = []
+            for d in sorted(dns):
+                if d.startswith("NOT_USED_"):
+                    ignored["NOT_USED_*"] += sum(len(f) for _p, _d, f in os.walk(Path(dp) / d, followlinks=False))
+                else:
+                    keep_dirs.append(d)
+            dns[:] = keep_dirs
             for fn in sorted(fns):
                 if fn.startswith("NOT_USED_"):
+                    ignored["NOT_USED_*"] += 1
                     continue
-                if fn == "Thumbs.db":
-                    thumbs += 1
+                if fn in IGNORED_NAMES:
+                    ignored[fn] += 1
                     continue
-                assert fn.endswith(".png"), ("non-PNG file in the image folders", str(Path(dp) / fn))
+                assert fn.endswith(".png"), ("unexpected non-PNG file in the image folders", str(Path(dp) / fn))
                 rel = (Path(dp) / fn).relative_to(sud)
                 parts = rel.parts
                 assert len(parts) >= 3 and parts[1] in SUBSITES, ("path has no GS/SOR component under stageB*/", str(rel))
                 pngs.append(dict(relpath=str(rel), subsite=parts[1], parts=parts))
-    assert thumbs == n_thumbs_expected, ("Thumbs.db count", thumbs, n_thumbs_expected)
-    return pngs, thumbs
+    assert ignored["Thumbs.db"] == n_thumbs_expected, ("Thumbs.db count", ignored["Thumbs.db"], n_thumbs_expected)
+    return pngs, ignored
 
 
 def image_key(parts, mode):
@@ -170,7 +184,8 @@
     assert sum(g["cells"] for g in allgt) == expect.n_cells, ("GT cell total", sum(g["cells"] for g in allgt), expect.n_cells)
     assert all(g["cells"] > 0 for g in allgt), "a GT cell count is not positive"
 
-    pngs, n_thumbs = list_images(sud, expect.n_thumbs)
+    pngs, ignored = list_images(sud, expect.n_thumbs)
+    n_thumbs = ignored["Thumbs.db"]
     assert len(pngs) == expect.n_png, ("PNG count", len(pngs), expect.n_png)
     by_key = {s: {g["key"]: g for g in gt[s]} for s in SUBSITES}
     used = Counter()
@@ -213,7 +228,7 @@
     else:
         n_sums = None
     dist = {s: dict(sorted(Counter(Counter(r["patient_id"] for r in rows if r["subsite"] == s).values()).items())) for s in per_site}
-    report = dict(stage="index", n_png=len(rows), n_thumbs_dropped=n_thumbs, n_gt_rows=len(allgt), gt_cells_total=sum(g["cells"] for g in allgt), per_site=per_site,
+    report = dict(stage="index", n_png=len(rows), n_thumbs_dropped=n_thumbs, ignored_files_by_class=ignored, n_gt_rows=len(allgt), gt_cells_total=sum(g["cells"] for g in allgt), per_site=per_site,
                   images_per_patient_distribution=dist, patient_source=C.PATIENT_SOURCE, patient_col=C.PATIENT_COL, patient_re=C.PATIENT_RE, image_key_mode=key_mode,
                   gt_sha256=gt_sha, png_sums_lines_verified=n_sums, png_sums_pin=(C.PIN_PNG_SUMS if pins is not None else None), pins_asserted=pins is not None)
     return rows, report
```

## 7. diff：test_sudan_index.py
```diff
--- scripts_sudan_v3/test_sudan_index.py	2026-12-05 11:14:37
+++ scripts_sudan_v3e1/test_sudan_index.py	2026-12-05 11:50:09
@@ -21,7 +21,7 @@
     path.write_bytes((b"\xef\xbb\xbf" if bom else b"") + txt.encode("utf-8"))
 
 
-def make_tree(root, *, thumbs=2, extra_png=False, drop_gt_row=False, dup_name=False, patient_clash=False, folder_mismatch=False):
+def make_tree(root, *, thumbs=2, noise=False, unknown=None, extra_png=False, drop_gt_row=False, dup_name=False, patient_clash=False, folder_mismatch=False):
     """GS: patients g1 (2 images), g2 (1); SOR: s1 (2), s2 (1).  GS image ids carry no '.png', SOR ids do.  10 cells per image."""
     root = Path(root)
     gs = [("g1", "g1_a", 10, 0), ("g1", "g1_b", 10, 0), ("g2", "g2_a", 10, 0)]
@@ -45,6 +45,15 @@
         (d / f"Thumbs.db" if k < 2 else d / f"Thumbs{k}.db").write_bytes(b"t")
     (root / "stageB" / "NOT_USED_old").mkdir(parents=True, exist_ok=True)
     (root / "stageB" / "NOT_USED_old" / "z.png").write_bytes(b"ignored")
+    if noise:      # the non-image files found in the real download folders (erratum E1)
+        (root / "stageB" / "FETCH_LOG.tsv").write_text("log\n")
+        (root / "stageB2" / "FETCH_LOG.tsv").write_text("log\n")
+        (root / "stageB" / "SHA256SUMS").write_text("0" * 64 + "  x\n")
+        (root / "stageB" / "GS" / "g1_1" / "NOT_USED_partial_g1_c.png").write_bytes(b"partial")
+        (root / "stageB2" / "NOT_USED_dir").mkdir(exist_ok=True)
+        (root / "stageB2" / "NOT_USED_dir" / "q.png").write_bytes(b"q")
+    if unknown:
+        (root / "stageB" / "GS" / "g1_1" / unknown).write_bytes(b"?")
     if extra_png:
         (root / "stageB" / "GS" / "g1_1" / "extra.png").write_bytes(b"x")
     if dup_name:
@@ -83,6 +92,33 @@
         rows, _ = self.build(folder_mismatch=True)       # folders no longer equal <patient>_<slide>; patient still comes from the GT table
         self.assertEqual({r["patient_id"] for r in rows if r["subsite"] == "GS"}, {"g1", "g2"})
 
+    def test_E1_known_non_image_files_are_ignored_and_counted(self):
+        rows, rep = self.build(noise=True)
+        self.assertEqual(len(rows), 6)                                     # only the real PNGs
+        self.assertTrue(all("NOT_USED_" not in r["png_relpath"] for r in rows))
+        ig = rep["ignored_files_by_class"]
+        self.assertEqual(ig["FETCH_LOG.tsv"], 2)
+        self.assertEqual(ig["SHA256SUMS"], 1)
+        self.assertEqual(ig["Thumbs.db"], 2)
+        self.assertEqual(ig["NOT_USED_*"], 3)                              # partial png, png below stageB2/NOT_USED_dir, z.png below stageB/NOT_USED_old (always in make_tree)
+        self.assertEqual(rep["n_png"], 6)
+
+    def test_E1_unknown_file_stops(self):
+        for name in ("notes.txt", "g1_x.jpg", "Thumbs.DB", "FETCH_LOG.tsv.bak", "readme"):
+            with self.assertRaises(AssertionError, msg=name):
+                self.build(noise=True, unknown=name)
+
+    def test_E1_png_must_be_in_the_sums_file(self):
+        root = make_tree(self.tmp / "e1s", noise=True)
+        rows, _ = I.build_index(root, expect=EXPECT, pins=None)
+        short = root / "SHA256SUMS_short.txt"
+        short.write_text("".join(f"{r['png_sha256']}  {r['png_relpath']}\n" for r in rows[:-1]))
+        with self.assertRaises(AssertionError):
+            I.build_index(root, expect=EXPECT, pins=None, sums_path=short)
+        full = root / "SHA256SUMS_full.txt"
+        full.write_text("".join(f"{r['png_sha256']}  {r['png_relpath']}\n" for r in rows))
+        self.assertEqual(I.build_index(root, expect=EXPECT, pins=None, sums_path=full)[1]["png_sums_lines_verified"], 6)
+
     def test_thumbs_count_must_be_exact(self):
         with self.assertRaises(AssertionError):
             self.build(thumbs=1)
```
