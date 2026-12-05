# P5a 预注册草案：NLM Malaria Screener 苏丹站（GS、SOR）FPR-only 外部确认（DRAFT v4，2026-12-04；未封存）

- **版本**：v4 在 v3 基础上按实验管理 2026-12-05 VM 测试结果修改 3.2 的 r0 规则（见文末“v3→v4 改动清单”）；v1、v2、v3 保留，不改。v3 的版本说明：v3 在 v2 基础上按实验管理 2026-12-05 的六项修改（见文末“v2→v3 改动清单”）修改。
- **状态**：只写。待实验管理完成第 11 节"封存前清单"，再由用户批准封存。**到目前为止，苏丹站没有任何图像经过检测器或分类器。**
- **性质**：P5a（AIIM 投稿）的第四个外部确认站。只确认 FPR 控制（覆盖率），不评估灵敏度。判定对象：DE-Grid（代码名 S3）与 Split-Select 设计效应分支（SPLIT6_DE，见第 5.1 节）。冻结原版 Split-Select（SPLIT6）照跑，只报告。代码名的对应关系见 `P5a_CertBound/s3_robustness_20261128/code/P5a_S3_prereg_addendum_DRAFT_v1r2_20261128.md:39`。
- **格式**：仿 `public_repo_20261125T215830Z/preregistration/PREREG_P5_W1_M5_20261030_定稿稿draft10.md`（下称"M5 预注册"）。路径若不另注，均相对 `<P5_ROOT>/`。"methods""results"指本会话 scratchpad 中的 `aiim_r6_build/sections/r1_methods.tex` 和 `r1_results.tex`。
- **配套规格与脚本**：同目录 `P5a_Sudan_scoring_script_SPEC_v2.md`（脚本规格）和 `scripts_sudan_v3/`（脚本；与 SPEC 有出入处以本预注册为准）。

## 0. 冻结物（沿用 M5 预注册，不改）

### 0.1 规则与常数
| 量 | 值 | 出处 |
|---|---|---|
| 目标 ε | 主 0.10，另报 0.05 | `results_src/m3/k2prep/m3_replay_lib.py:18`；M5 预注册 :139 |
| δ，单候选水平 | 0.10，δ/3 | `results_src/m3/split/m3_split_dev_eval.py:43`；methods:103 |
| 每次认证的标注视野数 m | 22 | `m3_replay_lib.py:18`；M5 预注册 :109；methods:244 |
| 种子 × 抽样次数 | 5（41–45）× 200 = 1,000 次/格 | `m3_replay_lib.py:18` |
| 居中候选 | c0、c1s、c2s；n_s = 20，r_low = 0.70 | `m3_replay_lib.py:18、44–48`；methods:236 |
| 网格 | G = 200，取 22 个视野合并阴性的分位数，去重后降序 | `m3_split_dev_eval.py:100`；methods:144 |
| DE-Grid 上界 b1u | ANOVA ICC 上限 + 设计效应 + Clopper-Pearson | `m3_replay_lib.py:29–36`；methods:117–142 |
| 固定序列检验 | 从 τ1 往下，第一处不通过即停 | `m3_replay_lib.py:99–105` |
| 候选选择与回退 | 认证候选中按灵敏度选；clicks = 0 时取第一个已认证候选（顺序 c0、c1s、c2s）；都不认证时回退到 c0 的 τ1 | `m3_split_dev_eval.py:117–123`（:120）；methods:148 |
| Split-Select | m_s = 6，m_c = 16；L_s 选界，平局次序 b1u > K1 > K1-v；(C1) 所选界在 L_c 上以 δ/3 认证 p_R；(C2) p_s(τ) ≤ ε | `m3_split_dev_eval.py:44、65–69、141–171`；`results_src/m5/m5_confirm_e3.py:80`；methods:179、236 |
| Bootstrap-t 与退化处理 | B = 999；s_e ≤ 1e-9·max(1, max\|e\|) 时 UB = +∞；丢弃比例 > 5% 时不认证 | `m3_k12_dev_eval.py:38、41、73–75`；`m3_k1vb_dev_eval.py:38–45` |
| Platt q | 每个种子冻结；数值取自 sp.json（364ebc08）的 platt 字段，并断言与 M5 预注册第 0.2 节所列数值逐位相等（只比对常量和文件，与 scipy 版本无关）；NIH 验证折在 VM 上重新拟合一次仅作诊断，最大绝对差 ≤ 1e-6，否则 STOP（见 4.1） | M5 预注册 :33–48 |
| 覆盖率 | 返回阈值（已认证或回退）处真实站点 FPR ≤ ε 的抽样比例 | `m3_k12_dev_eval.py:175`；`m3_replay_lib.py:92`；methods:148 |
| 覆盖率判定线 | 冻结的 GATE_LO = 0.88；同时报告与 1 − δ = 0.90 的差距 | `m3_split_dev_eval.py:45`；methods:250；M5 预注册 :141 |
| 异常标记 | 异常次数 > 抽样数的 1% | `m3_k12_dev_eval.py:40、178` |
| 种子聚类 90% 区间（只报告） | CI_B = 10,000，种子 20261101 | `m3_k12_dev_eval.py:38、162–166` |

### 0.2 冻结代码（shasum 原始输出；2026-12-04T17:35Z 在 Mac 核对，与 M5 预注册 :16–22、:82–93 一致）
```
cbf1e7f4f33dd1c74cbfd0f3ac4d34a397e8a7ef44b82c9365ca117733bf6457  results_src/m3/split/m3_split_dev_eval.py
ed9d1f17701c9f30e92df0152a1c10bec6f7ee2d2bc392e65d617962ff0081de  results_src/m3/k2prep/m3_replay_lib.py
0091a3337074a227e404f0585966b87a9f5e9e55cfbb8dd766df7e4618893b67  results_src/m3/k2prep/m3_k12_dev_eval.py
75eb9afd3a130b00170757c4027f8b158bf95deb0ad6124229e9292c60e2d1ad  results_src/m3/stress/m3_stress.py
7b7e6ecda22b789c573451c757b6e197d747f77e10bcfc201ccdb85921e25abd  results_src/m3/k1vb/m3_k1vb_dev_eval.py
0e6aa9f8f423dbaed286db969afa8a14c9ce477e37bba962732d3b411002147c  results_src/m3/k1vb/m3_k1v_precheck.py
594e3549e3cdc6fb93b0d50e54439c36a91b48919598c328c287fa79bbdba48d  results_src/mh/mh_infer.py
e638f61e146e69c8f6993f3eb9c2ea42d2a7f5edcd7bce4e2c2ba889e078de68  stage1/p5stage/prod.py
5432a2fe4e78668388dff5143863ac2f8c2f38905700d6561e0242aabaec126a  results_src/m5/vendor/e7_crop_v2.py
03ac6a67104b79719996af5b37c73c924d8df3a51444ffdb81fcc2b48290d8b5  results_src/m5/m5_confirm_e3.py   （只作结构模板，不调用）
dde8c9bad1fd7e5d9e5d87dbc78f4d217c43fd796ee314c0330fbf0e26c32142  results_src/m5/m5_construct.py    （只作结构模板，不调用）
```
- 不用 `m3_splitr_dev_eval.py`，不报告 p_R（ND-10）。
- Platt 来源：sp.json 364ebc08…（M5 预注册 :26）的 platt 字段；NIH 验证折 6 个文件（:43–48）只用于 VM 上的诊断性重拟合。sp.json 必须在 VM 上可读；验证折是否在 VM 上，列入第 11 节，不在则诊断写 not available，pin 检查照常必须通过。

### 0.3 分类器与推理前端（同 M5 预注册 0.4）
- A2 的 5 个冻结检查点（种子 41–45），sha 见 M5 预注册 :66–70；malarianet.py c51cc13d（:73）。sha 不符即停止。
- 前端：`legacy_float_pr_od`，即每张裁剪按中位光密度归一化（`stage1/p5stage/prod.py:76–88`；methods:13）。之后 BILINEAR 缩放到 128 × 128，再做 ImageNet 归一化，batch 512；分数 s = logit[1] − logit[0]。代码逐字复制自 `results_src/mh/mh_infer.py:11、13–24、28–33`，并逐行断言。GPU 上用 torch 默认设置，cudnn.benchmark = False。裁剪文件在 VM 本地，推理直接读文件。

## 1. 数据（目前只读过元数据）
- **来源与许可**：NLM Malaria Screener – Sudan Dataset（SudanData.zip，data.lhncbc.nlm.nih.gov）。许可允许再分发，条件是注明 "Courtesy of the U.S. National Library of Medicine"，并引用 Yu H, Mohammed FO, Abdel Hamid MM, et al., Malaria Journal 2023。
- **VM 上的位置**：`<DATA>/p5a_sudan_20261204T114455Z/`。
  - stageA 含 GT 表、Readme 和许可文件（`工作记录/对话要点与决定.md:10085–10086`）。
  - stageB（145）和 stageB2（283）共 428 个成员。其中 406 张是 PNG 视野图；另 22 个是 Thumbs.db，不是图像，予以排除（`对话要点与决定.md:10138`）。
- **入选范围**：只用"Negative Samples"中阴性患者的薄涂片。患者阴阳性按厚涂片判定（`工作记录/P5a_第二确认站候选检索_20261204.md:36`）。这 406 行的 infected_count_gt 全部为 0。
- **子站**：GS 197 个视野、SOR 209 个视野（`第二确认站候选检索_20261204.md:29`）；每院 45 名病人；GT 细胞数合计 107,239 个（`对话要点与决定.md:10086`）。
- **图像**：GS 为 4128 × 3096，SOR 为 3096 × 4128，均为圆形视野（`第二确认站候选检索_20261204.md:26`）。
- **GT 只有整图计数**：字段为 `cell_count_gt` 和 `infected_count_gt`，没有坐标，也没有框（`第二确认站候选检索_20261204.md:33–34`）。本预注册只用 `cell_count_gt`，用途见第 3 节；认证计算一律不读 GT。

## 2. 单位、抽样与随机流
### 2.1 单位与分析总体
- **视野 = 图像，聚类 = 病人。** 冻结规则按视野做不放回简单随机抽样（methods:66）。病人层只作第 6 节的描述。
- **分析总体**：GS（判定）、SOR（判定）、合并（只报告）。每个总体各自做标签无关的居中（`m3_replay_lib.py:87–88`）。

### 2.2 每次认证样本
- 从抽样框中不放回抽取 m = 22 个视野（`m3_split_dev_eval.py:95`）。
- Split-Select 用独立随机排列把它们分成 L_s = 6 与 L_c = 16（:103、:141）。

### 2.3 行序与视野编号
- field_id = `"{subsite}|{patient_id}|{image_stem}"`。按 (subsite, patient_id, 图像文件名) 做 Python 字符串字典序排序。冻结代码用 `np.unique(g)` 生成视野表（`m3_replay_lib.py:87`），所以抽样框的顺序就是病人 id 的字典序。
- **patient_id 的解析规则（占位，封存前由实验管理在 VM 上只读核实后填入）**：
  - 来源 A，**路径**：patient_id 取自图像所在的病人子文件夹名（或文件名前缀），解析式写成 `PATIENT_RE = <待填>`，作用于相对 "Negative Samples" 的路径；
  - 来源 B，**GT 表**：patient_id 取自 GT CSV 中的病人列（列名 `<待填>`），按图像名与表连接。
  - 两个来源都存在时，以 GT 表为准，并断言两者逐行一致。脚本还要断言：每张图恰好对应一个病人，每个病人只属于一个子站，GS 和 SOR 各 45 人。
  - 封存稿须写明最终采用 A 还是 B，并写定 `PATIENT_RE` 或列名。

### 2.4 随机流键（ND-9）
- REV-1 抽样流为 `default_rng([20261022, key8, ai, seed, m, sidx])`（`m3_split_dev_eval.py:93`）。苏丹站取 key8 = 20261204；sidx 为 GS 6、SOR 7、合并 8。
- SPLIT 分组流 `[20261102, site index, …]` 和 bootstrap 流 `[20261101, site index, …]`（:103、:149）中，site index 取 GS 5、SOR 6、合并 7。
- 两阶段抽样（第 6 节）用 key8 = 20261205。
- 以下已用过的键，脚本断言不得重合：
  - 开发站：key8 ∈ {8, 31}，sidx ∈ {0, 1, 2}，site index 0–3（`m3_replay_lib.py:20`；`m3_split_dev_eval.py:201`）；
  - M5：key8 = 20261104，sidx = 5，site index 4（`m5_confirm_e3.py:26、55、122–123`）。

### 2.5 图像少的病人
- 主分析按视野抽样，不对病人做删除或加权。
- 两阶段抽样只从图像数 ≥ 2 的病人中抽取，被排除的人数照实报告。

## 3. 候选细胞（冻结检测器；GT 只用细胞总数）
### 3.1 检测器
- 使用冻结的 Lacuna-B Hough 检测器（`results_src/m5/vendor/e7_crop_v2.py`，sha 5432a2fe），按 `m5_construct.py:4–6` 的做法逐字复制并逐行断言：
  - `sc = 20.0/r0`，检测参数为 `HoughCircles(dp=1, minDist=20, param1=30, param2=15, minRadius=12, maxRadius=28)`（:41–43）；
  - 视野掩膜取灰度 > 40 的最大连通域并填洞（:47–53）；
  - 圆心离掩膜边界 ≥ 2r（:59）；去重条件为圆心距 ≥ r（:60）；
  - 与 GT 框重叠的检测排除（:57），本站没有框，此条为空操作；
  - 裁剪为检测方框加 PAD = 5（:7、:29–31、:62）。
- 所有保留下来的检测都标为阴性。这与 M5 和 Lacuna-B 中"negatives derived by a detector"的标签假设相同（methods:66）。

### 3.2 尺度 r0（ND-2 = a）
- 两个子站分别处理，分两步（v4）。在 r0 ∈ {30, 35, …, 140}（23 个值，单位为原图像素）上，对该子站的**全部**图像运行检测器，得到检测数 D_i。
  - **(a) 计数平台**：对每个 r0 取 ratio_i = D_i / GT_i 的中位数 med(r0)，统计量为 |med(r0) − 1|（D_i = 0 时 ratio_i = 0）。平台 = 所有达到统计量最小值（浮点数严格相等）的 r0，按升序排列。平台中点 r0_mid = 平台中居中的网格点（下标 (n − 1) // 2；个数为偶数时取较小的那个）。
  - **(b) 半径定尺度**：在 r0_mid 上，取该子站全部校准图像里检测器保留的全部检测（e7 第 61 行 `kept.append((cx, cy, r))`，r = c[2]/sc，单位为原图像素），r0 = 这些半径的中位数所对应的最接近的网格点（与两个网格点等距时取较小的）。**若该网格点不在 (a) 的平台内，或 r0_mid 上没有任何检测，则 STOP**（不改规则、不改常数，按勘误报告）。
  - **理由**：VM 上的测试表明，在真实半径 60 的合成图上，检测数在 r0 = 40–100 整段都等于 39，检测数本身定不了尺度；而 r0 决定裁剪前的缩放（20/r0），裁剪大小直接影响分类器输入和 FPR，所以需要用检出圆的半径来定。（v3 的“只取并列中点”作废。）
- GT_i 只用 `cell_count_gt`（细胞总数），**不用** `infected_count_gt`（全为 0）。这一步不加载分类器，也不查看裁剪内容。
- **目视核对**：每个子站在所选 r0 下用固定种子随机抽 24 个检测，做成拼图（原图局部加绿色检测圆，不显示任何分数）。实验管理判定"≥ 20/24 框住单个完整细胞"，该子站才放行。此标准同 `勘误_E-M5-1_M5构造尺度门槛_20261030.md:22–24`。

### 3.3 计数容差与停止条件（ND-3）
- **图像层**：ratio_i = D_i / GT_i。ratio_i 落在 [0.50, 1.50] 之外的图像排除：既不进入抽样框，也不进入真实 FPR 的总体。被排除的图像逐张报告。这一步只依赖计数，发生在分类器运行之前。
- **子站层**：出现以下任一情况，该子站构造失败，不判定，只报告构造事实（与 E-M5-1 对 LCM 的处理一致，:30–34）：
  - 被排除图像 > 10%；
  - 保留图像的 ratio 中位数不在 [0.70, 1.15] 内；
  - 目视核对 < 20/24。
  两个子站都失败时，本确认停止，按勘误报告。下界 0.70 沿用 M5 的召回门槛（M5 预注册 :122）。
- 视野内检测数为 0 时，冻结代码会把该视野移出抽样框（`m3_replay_lib.py:90`）；这类图像在图像层就已排除。

### 3.4 抽样框
- 评估总体 = 子站的全部视野减去第 3.3 节排除的图像。抽样框 = 评估总体中阴性数 ≥ 1 的视野。合并总体 = GS 与 SOR 评估总体的并集。

## 4. 真实 FPR、覆盖率与预测
### 4.1 真实站点 FPR
- 冻结分类器对评估总体内的全部检测对象打分。p_k(τ) = 居中分数 ≥ τ 的对象数 / 全部对象数（methods:59–63；`fpr_at`，`m3_replay_lib.py:92`）。所有对象都是阴性，所以 FPR = 被判为阳性的对象所占比例。
- 灵敏度不评估。冻结代码的 `sens_at` 在没有阳性时会出现 0/0，但它只进入 sens、dse、dso 三个记录字段（`m3_split_dev_eval.py:112–115`），不影响认证、候选选择（:120）和 fpr。脚本把这三个字段替换为哨兵值，并断言汇总时不读取它们（SPEC v2 §4.2、§4.4）。

- **Platt q（v3，偏离 M5 的做法）**：每个种子的 (a, b) 直接取自 sp.json 的 platt 字段，并断言与 M5 预注册 0.2 节所列常数逐位相等；评估在 VM 上进行，不再在 Mac 上重新拟合后逐位比对。VM 上若有 NIH 验证折，则用 `KV.load_nihval` / `KV.platt` 重新拟合一次，只作诊断，报告 5 个种子 (a, b) 与 pin 的最大绝对差，判据 ≤ 1e-6，不过则 STOP；没有验证折时，诊断写 not available，pin 检查仍须通过。
  - **与 M5 的差别和原因**：M5 在 Mac 上重算 Platt 并要求逐位等于 sp.json（M5 预注册 :158；勘误 E-M5-3），原因是 VM 与 Mac 的 scipy 版本不同（M5 风险 17：1.15.3 对 1.16.3，差 ≤ 1e-7）。本站按用户规则（Mac 不参与实验）在 VM 上评估，所以不再要求重拟合逐位相等。
  - **影响**：苏丹的 q 与 M5 所用的是同一组参数数值（直接取自同一 sp.json），因此 q 不受 VM scipy 版本影响。认证规则本身（S3、SPLIT6_DE）不用 q，只有冻结的 K1-v 臂和 select_bound 中 K1-v 的宽度用到 q。重拟合诊断只能发现 NIH 验证折文件或环境异常，不改变所用数值。

### 4.2 覆盖率
- 定义沿用冻结代码（`m3_k12_dev_eval.py:175`）。以下各项另报：by_class（:170–174）、"不认证"比例、p(τ̂) 的均值与中位数、ε − 均值 p(τ̂)、种子聚类 90% 区间、覆盖率与 0.90 的差。

### 4.3 事先写明的预测：冻结原版 SPLIT6 在全阴性站点上 100% 不认证
- **残差恒为 0**：每个视野 c_f = n_f，且 g_f(τ) = X_f(τ)，所以 K1 的残差 e = (x − εn) − w 在浮点运算下恒为 0。出处：`m3_split_dev_eval.py:130–148`（:131–133 写出 z − w；选界时的 es_t 见 :147），认证时的 e_c 见 :156–157。这与 methods:163 的恒等式 e_f = −(X_f⁺ − ε n_f⁺) 一致。
- **选界必选 K1**：`select_bound`（`m3_split_dev_eval.py:65–69`）中 W_K1 = 0，而 W_b1u > 0。按 argmin 与平局次序 b1u > K1 > K1-v，每次抽样、每个候选都选中 K1。
- **K1 必定不认证**：`k1_ub_alpha` 遇到 s_e = 0 时返回 +∞（`m3_k1vb_dev_eval.py:41`）。于是 (C1) 在 τ1 处就不成立，三个候选都不认证，回退到 c0 的 τ1。
- **预测结果**（两个 ε，GS、SOR、合并都一样）：
  - "不认证"比例 = 1.000；
  - n_se0 = 3,000（每格 1,000 次抽样 × 3 个候选）；
  - bound_chosen 全部是 K1；
  - 覆盖率接近 1，但只来自回退阈值；
  - 无异常标记，因为返回 +∞ 不算异常。
- 这一预测由合成全阴性站点的 smoke 验证（SPEC v2 §6 (7)），smoke 不读苏丹的任何文件。观测与预测不符时如实报告。

## 5. 判定（GS、SOR 各自判定，两个都要通过；η = 0；全站 p 口径；判定档 ε = 0.10）
### 5.1 判定对象
- **DE-Grid（S3）**：冻结版。
- **Split-Select 设计效应分支（SPLIT6_DE）**：选界一步固定为 b1u，其余全部按冻结规则：m_s = 6，m_c = 16；(C1) 为 b1u 在 L_c 上以 δ/3 认证；(C2) 为 p_s(τ) ≤ ε；网格、候选、回退和随机流都不变。这一分支就是 methods:209 和 Table guarantees 中带渐近保证的那一支。
- **只报告、不判定**：冻结原版 SPLIT6（预测见第 4.3 节）、B1u_c1s、合并总体、ε = 0.05、两阶段抽样。

### 5.2 条件（对每个判定对象、每个子站分别判）
| # | 条件 | 判定线 | 出处与理由 |
|---|---|---|---|
| C-1 | 覆盖率 | ≥ 0.88（GATE_LO）；同时报告 coverage − 0.90 | `m3_split_dev_eval.py:45`；methods:250 |
| C-2 | 无异常标记 | 异常 ≤ 1% | `m3_k12_dev_eval.py:40、178`；M5 预注册 :143 |
| C-3 | 非空（ND-4） | "不认证"比例 ≤ 0.10 | 本站没有灵敏度判据。不加这一条，一条从不认证的规则也能靠回退阈值通过 C-1，第 4.3 节就是这样的例子。 |

| 结果 | 写法 |
|---|---|
| 某判定对象在 GS 和 SOR 上 C-1 至 C-3 全部通过 | 该规则"外部 FPR 确认通过（两家医院）" |
| 只有一个子站通过 | 该规则"未通过（一家通过、一家未通过）"，两家的结果都写明 |
| C-1、C-2 通过但 C-3 不通过 | "覆盖率守住，但'不认证'比例 > 0.10，确认不充分"，计为未通过 |
| 任一子站 C-1 不通过 | "外部 FPR 确认未通过"；做根因分析，不改规则，不重跑 |
| 子站构造失败（第 3.3 节） | 该子站不判定，该规则在本站计为"未能确认" |

- DE-Grid 与 SPLIT6_DE 分别给出结论，互不影响。
- **标签的优先级（v3，正式规则；脚本 `arm_label`）**：`not_confirmed`（任一判定子站构造失败）> `both_pass`（两站 C-1 至 C-3 全过）> `one_pass_fail`（恰有一站全过；即使另一站是 C-1 不过也记为此项，两站的 C-1/C-2/C-3 逐项写明）> `coverage_ok_but_vacuous_fail`（无一站全过，且两站的 C-1、C-2 都过，只是 C-3 不过）> `fail`（其余）。上表“任一子站 C-1 不通过”一行，在一站全过、另一站 C-1 不过时，由 `one_pass_fail` 覆盖。
- 不论结果如何，论文都写明：本站只确认 FPR；灵敏度与 ΔSens 的判据不适用；阴性来自检测器，只做过整图计数核对。

## 6. 只报告的内容
1. 构造统计：两个子站各自的 r0、ratio 分布、被排除的图像、每个视野的对象数、每个病人的图像数。
2. 冻结 SPLIT6：bound_chosen、(C2) 瓶颈次数、n_se0，与第 4.3 节的预测逐项对照；SPLIT6_DE 的半宽也一并记录。
3. 候选份额：c0、c1s、c2s、未认证各占多少。
4. 病人层聚类：以 c0 在 (1 − ε) 真实分位处的超阈指示，做两层 ANOVA，报告病人间与病人内视野间的 ICC。
5. 两阶段抽样（ND-6）：不放回抽 11 名病人，每人不放回抽 2 张，共 22 张；规则不变；只报告 S3 和 SPLIT6_DE 的覆盖率与"不认证"比例。
6. 源阈值 FPR（ND-8）：冻结的 NIH Youden 阈值文件若在第 11 节核查中找到，就按该文件报告每个种子在源阈值处的 FPR；找不到就写"不报告"，不新造阈值。2026-12-04 在 Mac 的 `Paper5_StainRef` 下用 grep 搜 "youden" 和常见变量名，没有找到。

## 7. 规则修正（不在本站判定）
- **问题**：残差恒为 0 时，差分界的半宽为 0，但退化规则（`m3_k1vb_dev_eval.py:41`；附注 A，`m3_k12_dev_eval.py:16`）返回 +∞。结果是零宽度的界总被选中，却永远不认证。
- **修正思路**：s_e = 0 时界宽为 0，上界就等于精确值 Zh = Sw_R + |R|·ē（`m3_k1vb_dev_eval.py:40`）；ē = 0 时 Zh 就是 R 上的精确和。修正版直接返回 Zh，不返回 +∞。
- **验证另行安排**：修正版在开发站点上另写问题卡、另做预注册和验证（含它对开发站结果的影响）。**苏丹站不判定修正版，也不计算、不读取修正版的结果**；本预注册的脚本中不出现修正版代码。

## 8. 单次读取流程
1. **账本**：VM 上的 `<DATA>/p5a_sudan_20261204T114455Z/LEDGER_sudan.tsv`（新文件）。每一步开始前用单独的命令写“开始”行，确认写入成功后才运行这一步；结束后写“完成”行。步骤标识（step）为：`index`、`construct-calib`、`construct-montage`、`construct-full`、`infer`、`eval`；构造（1 次）、推理（1 次，唯一一次）、判读（1 次，唯一一次）都在 VM 上。**正式格式（v3）**：每行四列，用制表符分隔：`utc`、`step`、`event`、`note`；event 取 `开始` 或 `完成`（脚本也接受 start/START/begin 与 done/DONE/finish）；以 `#` 开头的行和空行忽略。某 step 的最近一条 event 必须是开始，脚本才允许运行（所有脚本在读任何图像或分数之前检查）。
2. **结果目录**：每一步新建带 UTC 时间戳的目录，例如 `<DATA>/p5a_sudan_20261204T114455Z/construct_<UTC>/`、`~/P5_StainRef/runs/sudan_infer_<UTC>/`、VM 上的 `~/P5_StainRef/runs/sudan_confirm_<UTC>/`。文件一律以 "x" 方式打开写入；json 设 `allow_nan=False`；每个目录写 SHA256SUMS。不删除任何目录。
3. **VM 资源**：
   - 启动前，在同一条命令里检查 RUN.log/PIDS、MemAvailable ≥ 12 GB、`df -h /data` < 90%，并确认 CAN 没有在写 VM；
   - 预计写入：裁剪 ≤ 6 GB，logits ≤ 10 MB；
   - 运行时用 `nice -n 19`、`taskset -c 0-7`，OMP、MKL、OPENBLAS、NUMEXPR 的线程数各设为 4，`torch.set_num_threads(4)`，NPROC = 4；
   - 用 nohup 启动，60 秒后查看 `uptime`；经 <VM_HOST> 跳板访问。
4. **执行位置（v3）**：构造、推理和评估都在 VM 上（用户规则：Mac 不参与实验）。评估时 Platt 取自 sp.json 并与 pin 逐位比对，NIH 验证折重拟合只作诊断（4.1）；这与 M5（评估在 Mac）不同。传输只剩 VM 内部：推理目录直接作为评估输入，评估照样核对 SHA256SUMS、crop_sha256.txt 与 manifest。封存后、判读前须在 VM 上先跑一次 `--preflight`。
5. **技术失败**（沿用 M5 预注册 :136–137）：
   - 输出目录创建之前的断言失败不算读取。写勘误、修正后，换新目录重来，并记入账本。
   - 输出目录创建之后的失败，只按勘误报告，不重跑，也不改规则。
   - 推理在写出任何 logits 之前因 VM 资源问题中断的，由实验管理判断是否属于"未读到分数"；若是，写勘误后在新目录重启一次。
   - 构造失败按第 3.3 节处理，不改常数。

## 9. 风险
1. 阴性对象来自检测器，没有逐细胞的人工核实；白细胞、血小板和杂质都可能被计为阴性。
2. 因为没有框，r0 只能靠计数来定，可能存在多个 r0 拟合程度相近的情况；靠目视核对把关。
3. 手机拍的圆形视野可能有暗角，影响 `gray > 40` 掩膜（U-3）。
4. 没有阳性，所以灵敏度不可评；候选选择会退化为"第一个已认证候选"。
5. 冻结 SPLIT6 在本站退化（第 4.3 节）。
6. 病人层聚类不进入规则，只按第 6 节第 4、5 条描述。
7. 薄涂片中可能存在极少量漏判的感染细胞，会让真实 FPR 略偏高，方向对认证偏保守。
8. 评估环境的风险同 M5 风险 17（M5 预注册 :158）。

## 10. 稿件位置（ND-11）
- 正文站点表（tab_sites）加一行苏丹，写明细胞数、阴性数和标签来源；结果写判定结论。r0、ratio、预测对照、病人层描述、两阶段抽样和 ε = 0.05 放 SI。措辞归写作会话。

## 11. 封存前清单（实验管理核查，结果写回封存稿）
1. patient_id 的解析来源（A 路径 / B GT 表）和具体规则，经 VM 只读核实后填入 §2.3（U-1）。
2. 406 张 PNG 逐张的 sha256（按 §2.3 的行序），以及这份清单文件自身的 sha256。
3. 两院 GT CSV、Readme、许可文件的 sha256。
4. stageA、stageB、stageB2 下载清单的完整 64 位 sha（目前只知道前缀 list_stageA bcc9fd23、list_stageB c3654382；stageB2 的未知）。
5. sp.json 364ebc08 是否在 VM 上可读，及其 platt 字段与 M5 预注册 :35–39 的 pin 逐位相等（`--preflight`）；NIH 验证折 6 个文件（M5 预注册 :43–48）是否在 VM 上（在则诊断重拟合最大绝对差 ≤ 1e-6，不在则 not available）（U-6）。
6. 冻结 NIH Youden 阈值文件：找到则写出路径与 sha，找不到则把第 6 节第 6 条定为"不报告"（ND-8）。
7. SPEC v2 的全部脚本逐行审查，smoke 全部通过，并把各脚本的 sha 写入 §0。
8. 用户批准封存。

## 12. 不确定项
- **U-1**：patient_id 的来源，按 §2.3 的占位处理，见第 11 节第 1 条。
- **U-2**：GT 计数是否包含被视野边缘截断的细胞，尚未核实（`第二确认站候选检索_20261204.md:38`）。检测器会排除距边缘 < 2r 的细胞（`e7_crop_v2.py:59`），所以预计 ratio 略低于 1。
- **U-3**：掩膜阈值 40 未在手机图像上验证过（`e7_crop_v2.py:47`）。
- **U-4**：物镜倍数未核实（`第二确认站候选检索_20261204.md:26`）；r0 网格是估算出来的。
- **U-5**：PNG 是否带 alpha 通道或为 16 位，尚不清楚。
- **U-6**：见第 11 节第 5 条。
- **U-7**：已按 ND-1 解决，见第 5.1 节。
- **U-8**：已按裁定处理，判定线取 0.88，同时报告与 0.90 的差。
- **U-9**：站点表标签列的措辞，归写作会话。

## 裁定记录（实验管理，2026-12-04；ND-1 由用户决定）
| 编号 | 裁定 | v2 落实位置 |
|---|---|---|
| ND-1 | 选 (b)：主判定为 DE-Grid 与 Split-Select 设计效应分支（界固定为 b1u，其余冻结）。冻结原版 SPLIT6 照跑，只报告，并事先写明 100% 不认证的预测。另设"规则修正（不在本站判定）"一节。 | §4.3、§5.1、§7 |
| ND-2 | 选 (a)：用全部 406 张图的细胞总数定 r0，不用感染计数；加目视核对。 | §3.2 |
| ND-3 | 采用 v1 给出的容差与停止条件。 | §3.3 |
| ND-4 | 加非空判据："不认证"比例 ≤ 0.10，DE-Grid 与设计效应分支各自判定。 | §5.2 C-3 |
| ND-5 | GS、SOR 各自判定，两个都须通过；合并只报告。 | §2.1、§5 |
| ND-6 | 病人层两阶段抽样（11 人 × 2 张），只报告。 | §2.5、§6 第 5 条 |
| ND-7 | 账本为 VM 上的 `<DATA>/p5a_sudan_20261204T114455Z/LEDGER_sudan.tsv`（新文件）；结果目录另建，带 UTC 时间戳。 | §8 第 1、2 条 |
| ND-8 | 冻结 Youden 阈值文件找到就报告，找不到就写"不报告"，不新造阈值。 | §6 第 6 条、§11 第 6 条 |
| ND-9 | 随机流键采用 v1 所给的值。 | §2.4 |
| ND-10 | 删除 p_R 报告。 | §0.2 |
| ND-11 | 正文站点表加苏丹一行，细节放 SI。 | §10 |
| U-8 | 判定线用冻结的 GATE_LO = 0.88，同时报告与 0.90 的差。 | §0.1、§5.2 |
| U-1 | patient_id 写成占位，列出两种来源，封存前由实验管理在 VM 上只读核实。 | §2.3、§11 第 1 条 |
| U-6 | sp.json、NIH 验证折和 Platt 参数是否仍在，列入封存前清单。 | §11 第 5 条 |
| 清单 | 封存前须列出 406 张图逐张的 sha、GT/Readme/许可的 sha、下载清单的完整 sha。 | §11 第 2–4 条 |


## v2 → v3 改动清单（实验管理 2026-12-05 的六项要求）
| # | 改动 | 落实位置 |
|---|---|---|
| 1 | 评估从 Mac 改到 VM。Platt 不再重拟合后逐位比对：直接用 sp.json 的 platt 字段，并断言等于 M5 预注册 0.2 节的 pin（只比对常量和文件）；VM 上用 NIH 验证折重拟合一次只作诊断（最大绝对差 ≤ 1e-6，否则 STOP；没有验证折写 not available，pin 检查照常通过）。偏离 M5 做法的原因和影响见 4.1。 | 0.1 Platt 行、0.2、4.1、8.2、8.4、11.5；脚本 `platt_from_sp`、`platt_diagnostic`、`run_sudan_vm.sh eval` |
| 2 | r0 规则改为：统计量 abs(median(D_i/GT_i) − 1) 最小；并列取并列 r0 的居中网格点（偶数个取较小）；删去“并列取较小 r0”和对数损失。 | 3.2；脚本 `select_r0`；smoke 3 改为选中的 r0 在真实半径 ±15% 以内 |
| 3 | 线程数改读环境变量 SUDAN_THREADS，未设置即退出，不再默认 1；wrapper 导出 4；每个测试模块显式设 1。 | `sudan_caps.py`、各 test 文件、`run_sudan_vm.sh` |
| 4 | 台账行格式（utc、step、event、note，制表符分隔）写成正式格式。 | 8.1 |
| 5 | `arm_label` 的优先级写成正式规则。 | 5.2 |
| 6 | 测试默认在 VM 的 pyproject 环境里跑；README 写明环境、依赖和命令（nice 19、4 核上限、TMPDIR 不用 /tmp）。 | `scripts_sudan_v2/README.md` |

### 偏离记录（相对 M5 预注册的做法）
- **Platt 的取得与核对方式**：M5 在 Mac 上重新拟合并逐位比对 sp.json；本站直接取 sp.json 的常数，逐位比对 M5 pin，VM 上的重拟合只作 ≤ 1e-6 的诊断。原因：用户规则（Mac 不参与实验）与 M5 风险 17（VM 与 Mac 的 scipy 差 ≤ 1e-7）。影响：q 与 M5 的数值完全相同；不能再用“重拟合逐位相等”发现环境漂移，改由 ≤ 1e-6 诊断承担。
- **评估位置**：VM 而非 Mac（M5 勘误 E-M5-3 的两机分工在本站取消）。


## v3 → v4 改动清单（实验管理 2026-12-05，依据 VM 上 v2 测试的结果）
| # | 改动 | 落实位置 |
|---|---|---|
| 1 | 3.2 的 r0 规则改成两步：(a) 计数平台（所有 \|median ratio − 1\| 最小的 r0）；(b) 在平台中点 r0_mid 上取全部检出圆的半径（原图像素，e7 的 kept 元素第三项），r0 = 半径中位数最接近的网格点；落在平台外或没有检测则 STOP。原因：真实半径 60 的合成图上检测数在 r0 = 40–100 都等于 39，取中点得 70（+16.7%），计数定不了尺度。 | 3.2；脚本 `plateau_r0`、`plateau_mid`、`refine_r0`、`select_r0`、`R0Stop`；calib_report 增加 plateau、plateau_mid、median_detected_radius；smoke 3 改为合成图上 (b) 的结果在真实半径 ±15% 以内，另加“落在平台外则 STOP”的测试 |
| 2 | 测试优先读 SUDAN_FROZEN_ROOT（`sudan_common.P5_ROOT`）；e7 verbatim、refusal 和 pin 测试在缺文件时失败而不跳过。 | `sudan_common.py`、`test_sudan_common.py`、`test_sudan_construct.py` |
| 3 | 检查点位置可由 SUDAN_CKPT_DIR 指定（`sudan_common.ckpt_dir`）；README 写明预期路径和 5 个 sha。 | `scripts_sudan_v3/README.md`、`sudan_infer.py`、`run_sudan_vm.sh`、`test_sudan_infer.py` |


---

## 12. 封存记录（实验管理，2026-12-05T10:47:27Z；用户在对话中回复“封存”）

本节填入 §2.3 与 §11 的占位，在与其他各节冲突时以本节为准。封存后不再修改本文件；任何偏离只能以勘误形式另行记录。

- **基于的草稿**：P5a_Sudan_confirmation_prereg_DRAFT_v4.md，sha256 3240ece44225714e3b572a437a2881dd321c0df8bf5f098feea97cadf014f691。
- **patient_id（U-1，§2.3）**：来源 B，即 GT 表。GS 的列名是 `Patient_id`，SOR 的列名是 `patient_id`，按大小写不敏感匹配；读取时用 utf-8-sig 编码，行尾为 CRLF。SOR 的 image_id 带 `.png` 后缀，统一去掉。不从路径解析，因为有 8 张图的文件夹名与 GT 不一致（例如 0061b_1 对 0061b1）。核实结果（12-04，VM，只读）：406 张图全部对上 GT 中的唯一一行；GS 45 名病人 197 张图，SOR 45 名病人 209 张图，两个子站点之间没有重复病人。
- **数据 sha**：406 张图的清单 SHA256SUMS_406_png_preseal.txt 为 65cda8284528d231abba09c5d96d11769e93eb73481325c647e82a63b530510e；GS 阴性 GT 为 01eef5e37eacc575a5ef962ead2193d01c48f2598bc848206ca8b4bdc8296848；SOR 阴性 GT 为 0662889fd74bd19c1ca3923965a9af0a71a51f8a1e158ea03b36c4d0c6f0672f；许可 e9aba3de…；Readme e8a4c939…。
- **冻结代码（VM）**：<VM_HOME>/P5_StainRef/sudan_frozen_root_20261205T101107Z，10 个文件的 sha 全部等于 sudan_common.FROZEN 中的 pin（m5_bundle4_20261031T163921Z 的副本，e7_crop_v2.py 取自 thrfix_v2_src_20261107T234128Z）；sp.json 364ebc08…。checkpoint 目录为 <VM_HOME>/P5_StainRef/m5_bundle4_20261031T163921Z/results_src/m5/vendor，a2_s41–45 的 sha 等于 CKPT_SHAS。
- **Youden（ND-8）**：没有找到冻结的 Youden 阈值文件，按“不报告”处理。
- **脚本（scripts_sudan_v3，sha256）**：
```
dcfaaacf25c01bd3c10b86acbaee5ffb3e5590c295b67cbab9d823e4d94f9b7e  sudan_caps.py
9ab4e7e1ce68991385d5c126a83bf6025cc1b08ce3782471e86caea1f0a7c4a9  sudan_common.py
db12059ad0edbec8d9604c38185c08b07369d9912e2bf463b55e8d3f257affc1  sudan_confirm_eval.py
c18e442157243d7fd3592cc32949848e6f724d5751aabe1ad1ae36d6d125e3bd  sudan_construct.py
ab0f040c4664e410dabc6e682b0cd8a253fd856703ae8b95fa8d055b8aab1be3  sudan_index.py
b06e5d56680f806dfeb0843c82d4454a7b1e2f05ceade9ea4c9590fc013aad0b  sudan_infer.py
d9047a4e5e051ff0011f0ef81c66abd58c11a8f559029f9b776517cc5a3c4f54  synth_data.py
d9525a5f1bbea9258abac22032b546059cc87c872ff956ca8c008888fb002cc7  test_sudan_common.py
594fb2e75b5cda0e81615255496c2f49b0b6b8dd1c3696091cf43f9379b395ee  test_sudan_construct.py
944737ab59004a0e83eb23bc153bac14de6f1b1fc9a78a0b38bbb375ea9634b2  test_sudan_eval.py
d7be46c1943ee242092e9c62b8b1a97a7d6b101074aa68dec45f7eae8c66a0a1  test_sudan_index.py
ecaa00620478a66e0eb35df74bf4d2b9676f8b103937902a1e756346a31e3b05  test_sudan_infer.py
3d735660db88030a56aeb6baa31793b573b399986e94f829e595d7d86598fdbb  run_sudan_vm.sh
f5f462607bcf64fdca573382f1c18df5fae9b4bda8604878ebc35c7eb4cc98ff  README.md
```
- **测试**：VM pyproject 环境，105 个测试全部 OK，没有跳过；日志 sudan_unittest_v3_20261205T101507Z.log，sha 前缀 e2eaa6f7。
- **执行顺序**：index → construct-calib → construct-montage（目视核对 24 个裁剪，至少 20 个合格）→ construct-full → infer → eval。每一步之前，先单独写一行 LEDGER_sudan.tsv 的 start 行。eval 在 VM 上做，Platt 用钉死的数值（§4.1）。判读只读一次。
