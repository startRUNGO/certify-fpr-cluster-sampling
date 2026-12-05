# P5a 苏丹站确认：打分脚本规格（SPEC v2，2026-12-04；只写，不写代码，不运行）

- **对应预注册**：同目录 `P5a_Sudan_confirmation_prereg_DRAFT_v2.md`（下称"预注册"）。本规格与预注册不一致时，以预注册为准。v2 在 v1（089dee4b）的基础上按实验管理的裁定修改，改动记在文末"裁定记录"。
- **执行规则**：脚本只写不跑。逐行审查完毕、smoke 全部通过、预注册封存之后，才按预注册 §8 运行。任何改动都要附 diff 和新的 sha 交复审。
- **路径记号**：`<P5>` = `<P5_ROOT>`；`<SUD>` = VM 上的 `<DATA>/p5a_sudan_20261204T114455Z`；`<VMH>` = VM 上的 `~/P5_StainRef`；`LEDGER` = `<SUD>/LEDGER_sudan.tsv`。

## 0. 文件（全部新建，放在 `<P5>/results_src/sudan/`）
| 文件 | 在哪里运行 | 作用 |
|---|---|---|
| `sudan_index.py` | VM，CPU | 读 GT 表和文件清单，生成行序表 `index.csv`；不读图像像素 |
| `sudan_construct.py` | VM，CPU | 分三个阶段：`calib`（在 r0 网格上计数）、`montage`（拼图，供目视核对）、`full`（裁剪并写 manifest） |
| `sudan_infer.py` | VM，GPU | 用 5 个种子推理，写出 logits |
| `sudan_confirm_eval.py` | Mac | 核对输入，跑冻结规则，汇总并判定 |
| `sudan_*_smoke_local.py`（4 个） | Mac | 只用合成数据 |
| `run_sudan_vm.sh` | VM | 包装器：检查资源和账本，限制线程，用 nohup 启动 |

## 1. sudan_index.py
1. 对每份 GT 文件核对 sha 与 PINS 一致。表中须含 `cell_count_gt` 和图像名列。断言 406 行、`infected_count_gt` 全为 0、`cell_count_gt` 合计 107,239。`infected_count_gt` 只用来做这条断言，不参与其他计算。
2. 列出 stageB ∪ stageB2 中的文件，去掉恰好 22 个 `Thumbs.db`。断言余下全是 PNG，共 406 张，且与 GT 行一一对应。
3. 解析 subsite（GS 或 SOR）和 patient_id。规则沿用预注册 §2.3 的占位，封存前填入以下二者之一：
   - `PATIENT_SOURCE = "path"`，配 `PATIENT_RE`；
   - `PATIENT_SOURCE = "gt"`，配 `PATIENT_COL`。
   两个来源都可用时，以 GT 为准，并逐行断言两者一致。另断言：每张图恰好属于一个病人，每个病人只在一个子站；GS 45 人 197 张，SOR 45 人 209 张。
4. 按 (subsite, patient_id, 文件名) 的字典序排序，写出 `index.csv`，列为 row, field_id, subsite, patient_id, png_relpath, png_sha256, cell_count_gt。写到 `<SUD>/index_<UTC>/`，同时写 `index_report.json`（含病人图像数分布）和 SHA256SUMS。这一步生成的逐张 sha 清单就是预注册 §11 第 2 条的输入。

## 2. sudan_construct.py（不导入 torch，不加载分类器）
- **逐字复制**：从 `e7_crop_v2.py`（5432a2fe）复制第 41–43、47–54、55–61、30、7 行，在启动时逐行断言与原文件一致，做法同 `m5_construct.py:4–6`。传入 `bs = []`。
- **`calib` 阶段**：两个子站分别在 r0 ∈ {30, 35, …, 140} 上对全部图像只计算检测数 D_i，以 `cell_count_gt` 为分母，选出使 `median |ln(D_i/GT_i)|` 最小的 r0；平局取较小的 r0，D_i = 0 时记为 +∞。不读 `infected_count_gt`，也不写出任何裁剪。输出 `calib_report.json`。
- **`montage` 阶段**：用 `default_rng([20261204, 1 if GS else 2])` 抽 24 个检测，画出原图局部和绿色圆，不画任何分数。输出 `montage_{GS,SOR}.png`。
- **`full` 阶段**：以下条件全部满足才执行，否则拒绝：calib 报告的 sha 与参数一致；子站排除比例 ≤ 10%；保留图像的 ratio 中位数在 [0.70, 1.15]；`--visual_ok` 已列出该子站。对 ratio 在 [0.50, 1.50] 内的图像写出裁剪，标签全为 0。写出 `manifest.csv`（file, subsite, patient_id, field_id, idx, label, x0, y0, x1, y1, r, png_sha256）和 `full_report.json`。输出目录为 `<SUD>/construct_<UTC>/`，总量 ≤ 6 GB。

## 3. sudan_infer.py（GPU）
- **逐字复制**：从 `mh_infer.py` 复制第 11、13–24、28–33 行并断言一致。另断言以下 sha：prod.py e638f61e、malarianet.py c51cc13d，以及 5 个检查点（见预注册 §0.3）。
- **推理**：逐个裁剪先核对 sha，再调用 `load_one((path, True))`。种子按 41 → 45 依次推理，每个种子只推理一次。设 `cudnn.benchmark = False`，`torch.set_num_threads(4)`，`NPROC = 4`。
- **输出**：写到 `<VMH>/runs/sudan_infer_<UTC>/`，包括 `ids_sudan.npz`、`a2_s{41..45}_sudan_logits.npz`、`crop_sha256.txt`、`infer_record.json`、`SHA256SUMS`，全部以 "x" 打开。不加载 Platt，也不调用任何评估代码。

## 4. sudan_confirm_eval.py（Mac）
### 4.1 `--preflight`（不写任何文件）
- 核对冻结代码的 sha（预注册 §0.2）。
- Platt：用 `KV.load_nihval` 和 `KV.platt` 重算，结果须逐位等于 sp.json（仿 `m5_confirm_e3.py:173–174`）。
- 随机流键不得冲突：key8 取 20261204 或 20261205，不在 {8, 31, 20261104} 中；sidx 取 6、7、8，不在 {0, 1, 2, 5} 中；site index 取 5、6、7，不在 0–4 中。
- 拉回的目录：SHA256SUMS 列出的文件恰好是目录中现有的文件；`crop_sha256.txt` 与 manifest 逐行一致；ids 与 manifest 一致；logits 形状为 (N, 2)。
- 任何一项失败都不建输出目录。按预注册 §8 第 5 条，这种情况不算一次读取。
- 若已找到冻结的 Youden 阈值文件，对它做 sha 断言（ND-8）；没找到时，参数 `--youden` 必须为空，输出里写 `source_threshold_fpr: "not reported"`。

### 4.2 站点读取与 population 包装
- `SiteInputs.load_site` 返回 `(s, y=0, g=field_id)`，site 取 `sudan_gs`、`sudan_sor`、`sudan_pool` 之一（仿 `m5_confirm_e3.py:61–64`）。
- 在 `np.errstate(divide="ignore", invalid="ignore")` 下调用冻结的 `L.population`，之后只替换返回值中的 `sens_at`（改为恒为 0.0）、`orac_unc` 和 `orac_own`（都改为 0.0），并断言其余键的对象 id 不变。用上下文管理器临时替换 `L.population`，退出时恢复，并断言恢复后的函数与原函数是同一个对象。

### 4.3 评估
- **第一遍（冻结）**：在评估期间临时设置 `L.DEV = DEV_ORDER`，`DEV_ORDER = ("bbbc041_all", "mpidb_full", "lacuna_B", "mpidb_old", "m5_hcm", "sudan_gs", "sudan_sor", "sudan_pool")`；`L.SITECFG[site] = (20261204, sidx)`；`L.M = 22`；`SP.SPLITS = (6,)`。结束后全部恢复（同 `m5_confirm_e3.py:76–98`）。调用 `SP.run_site_seed`，只保留 `S3`、`SPLIT6`、`B1u_c1s` 三类行；`B1u_c0`、`K1`、`K1vB` 的行在函数内直接丢弃，并断言丢弃了至少一行（同 :92–93）。
- **第二遍（SPLIT6_DE）**：同样的设置，但把 `SP.select_bound` 临时换成一个包装：它先调用原函数取得 W，再返回 `('b1u', W)`。`Wc` 照常抽取（`m3_split_dev_eval.py:149`），所以随机流不变。断言：两遍的 S3 和 B1u_c1s 行逐字段相同；第二遍 CHOSEN 中全部是 b1u。第二遍的 `SPLIT6` 行改名为 `SPLIT6_DE`，其余行丢弃。
- **规则修正版不出现**：脚本里不得有返回 Zh 的分支（预注册 §7）。smoke 用 grep 断言 `k1_ub_alpha` 没有被替换或包装。
- 每个 (site, eps, arm) 恰好 1,000 行。

### 4.4 汇总（只算 FPR）
- `summarise_fpr` 复制自 `m3_k12_dev_eval.py:168–181`，只删去 sens、ds_own、ds_eps 三个键，其余照搬。`seed_ci` 调用冻结的原函数，rng 为 `default_rng(E.CI_SEED)`，按 arm → site → eps 的顺序调用。用一个记录访问的 dict 断言哨兵字段没有被读取。
- 额外输出：`coverage_minus_090`、`eps_minus_fpr_mean`、`cand_share`；`bound_chosen` 和 `c2_bottleneck_points`（`m3_split_dev_eval.py:211–214`）；`prediction_check`。`prediction_check` 只针对冻结的 SPLIT6，期望 cannot_certify = 1.0、n_se0 = 3,000、bound_chosen 全为 K1、flag 为 None；不符时如实写出。

### 4.5 判定（写死）
```
COV_MIN = 0.88   # 冻结 GATE_LO, m3_split_dev_eval.py:45
CC_MAX  = 0.10   # ND-4
JUDGED_ARMS  = ("S3", "SPLIT6_DE")          # 两个规则分别判定
JUDGED_SITES = ("sudan_gs", "sudan_sor")    # 两个子站都要通过
JUDGED_EPS   = 0.10
pass(arm, site) = coverage >= COV_MIN and flag is None and cannot_certify <= CC_MAX
rule_pass(arm)  = all(pass(arm, s) for s in JUDGED_SITES); 构造失败的子站 -> "not_confirmed"
```
- 标签（每个 arm 一个）：`both_pass`、`one_pass_fail`、`coverage_ok_but_vacuous_fail`、`fail`、`not_confirmed`。按预注册 §5.2 的表映射。

### 4.6 只报告的内容
- **病人层 ICC**：做两层 ANOVA，即病人与病人内视野两层。阈值取 c0 在 (1 − ε) 处的真实分位。
- **两阶段抽样**：随机流为 `default_rng([20261205, sidx, seed, d])`。从图像数 ≥ 2 的病人中不放回抽 11 名，每人不放回抽 2 张。之后写一个最小循环：网格构造逐字复制 `m3_split_dev_eval.py:99–102`，候选选择逐字复制 :117–123，只调用冻结的 `L.b1u` 和 `L.fixed_sequence`。只算 S3 和 SPLIT6_DE（后者复用冻结的 `split_conditions` 结构，b 固定为 b1u）。只报告覆盖率和"不认证"比例。
- **源阈值 FPR**：只在 §4.1 找到 Youden 文件时计算。
- **不计算 p_R**，也不导入 `m3_splitr_dev_eval.py`。

### 4.7 输出
- 写到 `<P5>/runs/sudan_confirm_<UTC>/`：`sudan_confirm.json`（`allow_nan=False`，以 "x" 打开）和 `SHA256SUMS`。json 中写入冻结代码的 sha、各项 pin、随机流键、Platt 参数、logits 的 sha、构造报告的 sha、cells、judgement、只报告的内容和 prediction_check。屏幕上只打印输出路径和 json 的 sha256。

## 5. run_sudan_vm.sh
- 参数：`index | construct-calib | construct-montage | construct-full | infer`。
- 在同一条命令里依次检查：RUN.log/PIDS 中没有其他链式作业；MemAvailable ≥ 12 GB；`/data` 使用率 < 90%。还要检查 `LEDGER` 中本步已有"开始"行、且之后没有对应的"完成"行。账本行由另一条单独的命令先写入，本脚本只读账本、不写。任何一项不满足，就以退出码 3 退出。
- 环境：`OMP_NUM_THREADS = MKL_NUM_THREADS = OPENBLAS_NUM_THREADS = NUMEXPR_NUM_THREADS = 4`，`NPROC = 4`。启动方式为 `nohup nice -n 19 taskset -c 0-7 python -I -B …`，60 秒后记录 `uptime`。
- 输出目录已存在时退出。不删除文件，不写 /tmp。

## 6. Smoke（合成数据，不读苏丹的任何文件）
1. index：用合成文件树检查以下坏例都能被拦下：Thumbs.db、行数对不上、文件重名、同一病人跨两个子站、`PATIENT_SOURCE` 两种来源不一致。
2. construct：改动一行逐字复制的代码，断言能失败。
3. construct：用合成的圆形视野图像测试，`calib` 选出的 r0 与真实半径相差不超过 15%。
4. construct：ratio 规则和子站停止规则的边界值，每个边界各测一例。
5. eval：在全阴性合成站点上，包装 population 前后，S3 行的 fpr、cert、cand 逐位相同。
6. eval：在有阳性的合成站点上关闭包装，S3 和 SPLIT6 的结果与直接调用冻结代码逐行相同。
7. eval：**验证 §4.3 的预测**。在全阴性合成站点上，冻结 SPLIT6 的 cannot_certify = 1.0，n_se0 = 3 × 行数，bound_chosen 全为 K1。
8. eval：两阶段循环在退化设定下（每个病人 1 张图，抽 22 名病人）与冻结 S3 逐行相同。
9. eval：SPLIT6_DE 的 CHOSEN 全为 b1u，且 S3 行与第一遍相同。
10. eval：以下情况各测一例，都应在建目录之前失败：随机流键冲突、Platt 不等、SHA256SUMS 列出的文件多或少、logits 形状不对、提供了 Youden 文件但其 sha 不符。
11. eval：输出 json 中没有 NaN；哨兵字段没有被读取；`k1_ub_alpha` 没有被替换，即不存在修正版。
- 全部通过后，把 smoke 输出的 sha 写入预注册 §0，作为预注册 §11 第 7 条。

## 裁定记录（相对 SPEC v1 的改动）
- **ND-1**：新增第二遍 `SPLIT6_DE`，与 S3 并列判定；冻结 SPLIT6 只报告，并做 `prediction_check`；规则修正版不进入脚本，用 smoke 11 断言（§4.3、§4.4、§6）。
- **ND-2**：`calib` 用全部图像，只用 `cell_count_gt`；删除检查集一项；保留 montage（§2）。
- **ND-3**：容差不变（§2）。
- **ND-4、ND-5**：`CC_MAX = 0.10`，两个 arm 分别判定，两个子站都必须通过；合并站点只报告（§4.5）。
- **ND-6**：两阶段抽样只报告（§4.6）。
- **ND-7**：`LEDGER` 设为 `<SUD>/LEDGER_sudan.tsv`；所有结果目录都带 UTC 时间戳（§0、§5）。
- **ND-8**：Youden 阈值找到才报告，否则写 "not reported"（§4.1、§4.6）。
- **ND-9**：随机流键不变（§4.1）。
- **ND-10**：删除 p_R（§4.6）。
- **U-1**：`PATIENT_SOURCE` 的两种来源写成占位（§1）。
- **U-8**：新增输出 `coverage_minus_090`（§4.4）。
