# in-silico DMS：虚拟 DMS 的实现目录
# In-silico DMS: implementation directory for the virtual DMS

**建立 / Created:** 2026-08-11 · **更新 / Updated:** 2026-08-12
**状态 / Status:** 环境全部搭好并逐项实测；dgpred 已跑完全库；组合模型尚未开工

> **策略文档在 `../MODELING-PLAN.md`**（目标、描述子分组、验证设计、成功标准、执行顺序）。
> 本文件只记录**这个目录里的东西**：装了什么、验证过什么、跑出了什么、怎么复现。

---

## 0. 先读这两条 / Read these first

### 0.1 噪声天花板 = 0.617

实验热图（6 位置 × 20 残基 = 120 格）分半重测相关 **0.446**，Spearman-Brown 校正后 **0.617**；
有统计力的 L2/T3/L23/L24 四列是 **0.580**。每格中位数只有 **1–3 条 barcode**。

**任何打分器对着这张热图的 Spearman 上限就是 ~0.62。** rho=0.40 意味着捕获了 65% 的可重现信号，
不是"只有 40% 准确"。**不并排报告天花板的相关系数是误导性的** —— 本目录所有结果必须带着
`data/exp_noise_ceiling.csv` 一起读。

热图是个**弱基准**，真正的结论应押在 §4 列出的高统计力聚合量上。

### 0.2 这不是"跑工具比准确率"

这是一个**组合模型**：多个非 MD 描述子各算机制链条上的一环，用湿实验拟合权重，
目标是能替代湿实验 DMS 的虚拟 DMS。单个工具跑不赢天花板是预期之内的，
**每个工具的作用是充当机制判别器** —— 谁相关就说明哪种物理在起作用。详见 `../MODELING-PLAN.md`。

---

## 1. 已跑出的结果 / Results so far

### 1.1 dgpred（Hessa/von Heijne 生物疏水标度）——**已完成，结论是排除**

| 口径 | n | rho | p |
|---|---|---|---|
| 单替换热图（114 格） | 114 | **+0.073** | 0.44 |
| 全库（蛋白变体级） | 1290 | **+0.112** | 5.3e-05 |
| 仅插入变体 | 626 | **+0.047** | 0.25 |
| 仅替换变体 | 664 | +0.171 | 9.4e-06 |
| **N 端插入** | 349 | **−0.243** | 4.5e-06 |
| 参考：电荷基线（K/R=+1, D/E=−1） | 114 | +0.183 | 0.051 |

**dgpred 输给了单特征电荷基线，且这是 n=1290 的 well-powered 零结果，不是功效不足。**
与 MD 子项目独立得出的「插入处于饱和区、原理上不具区分力」是两条证据链指向同一处
（全库 ΔG_app 范围 −6.18~−1.60，无一接近 +1.4 的失败阈值）。

**但它做对了一件事**：N/C 方向（实验 N +1.116 vs C +0.919，p=8.5e-83；dgpred N −4.283 vs
C −3.797，p=2.5e-18）。⚠️ 存疑：两侧侧翼（`DPF` vs `VRS`）本身组成就不同，
这个"不对称"可能只是侧翼差异的副产品。

### 1.2 ⭐ 诊断：dgpred 为什么失败（这是新方案的支点）

Hessa 模型的位置权重是**相对于提交序列中心**算的。我们提交 31 aa，但插入变体是 33 aa ——
**权重窗口整体变长并重新居中，每个残基的权重都被挪动**，包括未突变的核心残基。

**真实的膜由 19 个疏水核心残基钉死，不跟着我们的窗口移动。**

这精确解释了：替换变体（不改长度、窗口不滑）还有 0.171；插入变体（改长度、窗口滑动）
掉到 0.047 甚至反向 −0.243。

**⇒ 修正：把膜钉在核心上，显式计算埋深 `z = 到核心中心的残基数 × 1.5 Å`，
再套用已发表的深度依赖势能。** 这是 P0 阶段要验证的核心假说。

### 1.3 几何佐证

`mp_span_from_pdb` 独立判定这条 25 aa 螺旋只有 **19 个残基在膜内**（37.5 Å vs 双层核心 ~30 Å）
—— **两端各约 3 个残基露在膜外，正是被突变的那 6 个位置**。几何与库设计完全对上，
也与实验观察到的"核心后 Stop 截断不掉分、N 端插入不掉分"自洽。

### 1.4 质粒核对（2026-08-12）

`raw-data/snapgene-file/` 的 6 个质粒，用保守侧翼 `HTRGLDF` / `RKKLLYIFKQ` 做锚点读出 TM 盒子：

```
V-2543  Kymriah Reference   ACD IYIWAPLAGTCGVLLLSLVITLYC   KRG   ← 天然 CD8α TM
V-2547  Kymriah-proCAR3     AAD LLFILVAILGGLFGAIVAFLLAL    KRG   ← MD 的 T1
V-3118  proCAR3_1           AAD PLVLLFILVAILGGLFGAIVAFLLALV KRG  ← 比 T1 长 4 个残基
V-3119  proCAR3_2           AAD VALLVAFVAYYTALIALIFAILAT   KRG   ← T2
V-3120  proCAR3_3           AAD PLVLLLVLTLLVIFILYAIFGFTAWVV KRG  ← T3
V-3121  proCAR3_4           AAD PLVFLFILFLVAGLAYLFTVLLLILLLV KRG ← T4
```

**DMS 的 `WLTVALILGIFLGTFIAFWVVYLLW` 与其中任何一条都没有共有的 5-mer。**
proCAR2 是完全不同的构建体家族，**这 6 个质粒无法验证 DMS 的侧翼**（见 §5）。

⚠️ 附带发现，供 MD 子项目参考：**V-3118（proCAR3_1）里的 TM 比 MD 使用的 T1 长 4 个残基**
（多了 `PLVL` 前缀和 `V` 后缀），而 MD 的 T1 序列实际来自 V-2547。两边可能不是同一个版本。

---

## 2. 环境 / Environment

全部自包含在本目录，不污染 `~/.conda/envs`（那里的 `md_env` 属于 MD 子项目）。
一键重建：`00_env/rebuild_envs.sh`。

```bash
P=/vast/projects/callab_procar_boyue/proCAR-DMS-modeling/insilico-dms
$P/envs/dms/bin/python   # 分析/统计/绘图 + dgpred 客户端
$P/envs/ml/bin/python    # 学习类模型（GPU）
```

系统模块（无需安装）：`rosetta/3.14`（含 franklin2019/2021/2023.wts）、`pymol/3.1.0`、`alphafold/3.0.1`（备用）。

已克隆仓库：`03_thermompnn/ThermoMPNN/`（自带权重）、`05_topology/tmhmm.py/`（本地 TMHMM，无需联网）。

### 逐项实测记录 / Verified

| 检查项 | 结果 |
|---|---|
| 出网 GitHub/PyPI/HF/conda/dgpred/biolib | ✅ 全通 |
| Rosetta 基础打分 `score_jd2` | ✅ |
| **RosettaMP `franklin2019`** | ✅ `FaWaterToBilayerEnergy` + `memb_fa_params_2019.txt` 加载成功 |
| PyMOL 建 31 残基理想螺旋 | ✅ `04_rosettamp/procar2_tm_ideal.pdb` |
| 膜坐标定向 | ✅ 核心跨 z −18.8~+18.8 Å，N 端在 +z（胞外） |
| `mp_span_from_pdb` | ✅ `procar2_tm_mem.span`，TM 跨度 7–25 |
| `envs/dms` | ✅ pandas 3.0.5 / scipy 1.17.1 / sklearn 1.9.0 + statsmodels seaborn biopython |
| `envs/ml` | ✅ **torch 2.6.0+cu124** / fair-esm / pytorch-lightning 2.6.5 |
| **GPU 端到端** | ✅ 作业 29193134，`gpuq` A30 24 GB driver 580.159.03，`cuda available: True` |
| **dgpred 在线服务器** | ✅ 接口 + 回归测试通过（§3），**全库 1405 个变体已打分** |
| DeepTMHMM | ⚠️ **仅确认 biolib.com 可达，未提交过作业**；`tmhmm.py` 已克隆未验证 |

> **torch 用 CUDA 版**（2.6.0+cu124，cu124 wheel 最高到 2.6，所以主版本号低于 CPU 版的 2.13，
> 这是正常的而非降级失败）。工作量本身 CPU 也够，用 GPU 是为了后续跑 ESM-1v 集成与 3B 时不受限。

**建模单元**：`DPF | WLTVALILGIFLGTFIAFWVVYLLW | VRS`（31 aa）。DMS 位置 p ↔ 模型残基 p+3。
拓扑：N 端胞外（+z），C 端胞质（−z）。

---

## 3. dgpred 服务器接口 / dgpred access

**不需要密码。** 站点根目录的 "password protected" 是 2007 年的过期残留页，真正的应用在 `index.php`。

```
POST https://dgpred.cbr.su.se/results.php?program=TMpred
  multipart/form-data:  seq=<FASTA>  with_length=on  [allow_sub=on]
```

**回归测试**：提交 MD 子项目缓存的 T1–T4，返回 −3.277 / −2.103 / −5.006 / −5.867，
与 `dgpred_results.csv` 的 `dgapp_full_kcal_mol` **小数点后三位完全一致**。

```bash
envs/dms/bin/python 01_hessa_dstbl/score_dgpred.py selftest        # 必须先过这一关
envs/dms/bin/python 01_hessa_dstbl/score_dgpred.py score --set all # 全库，结果落盘缓存
```

> 使用礼节：小型学术服务器。60 条/请求、间隔 3 秒、结果缓存到 `dgpred_cache.json`，重跑零请求。

---

## 4. 评估设计 / Evaluation design

### 4.1 两类标尺，结论主要押在第二类

1. **热图层面**（114 格，天花板 0.617）—— 可直接看图，但统计力弱
2. **聚合量层面**（每档 425–677 barcode，精度高一个量级）—— **结论押这里**：
   - c−5→c+5 梯度（1.136 → 0.896）
   - 残基类别 × 位置矩阵
   - 插入长度效应（N 端 1911 条 vs C 端 1294 条 barcode）
   - 终止密码子位置效应（核心前 ≈0，核心后 1.06/1.12）

### 4.2 每个结果必须并排的三条参考线

天花板（0.617 / 0.580）、**电荷基线**（只用"是不是 D/E"，rho 0.183）、以及当前最好的模型。
**跑不赢电荷基线的工具没有增加任何信息。**

### 4.3 留出验证（决定能否替代湿实验）

拟合得好没有意义。必须留得狠 —— 完整定义见 `../MODELING-PLAN.md` §4：

- **V2 · 只用 N 端拟合 → 预测 C 端**（及反向）← 最关键，检验学到的是物理还是记忆
- **V3 · 只用替换拟合 → 预测插入** ← 检验能否外推到长度变化
- **V5 · 预测 T1–T4 排序** ← 外部验证集，4 个已知答案，表达差 4.48×

### 4.4 硬性的形状检验

除相关系数外，模型必须能重现：N/C 不对称的**方向与幅度**、Pro 在 c+3/c+4 差而 c−2 好、
W25 是六个位置里最敏感的。**一个靠"D/E 到处都差"拿到不错全局 rho 却预测不出这些的模型是不合格的。**

---

## 5. 未决项 / Open items

1. **侧翼 `DPF`/`VRS` 未验证。** 来源是 `02_Plotting.R:231-249` 里 `expand_deletion_to_core()`
   的**硬编码**（`c("W","F","P","D")` / `c("W","V","R","S")`），数据中无推导依据。
   barcode 只覆盖 c.1–12 + c.64–75，不含侧翼；6 个质粒里没有 proCAR2（§1.4）。
   - **唯一旁证**：c−2 / c+2 那两个 `W` 确实等于 W1 / W25，与 `base_seq` 吻合。
   - **缓解**：用质粒家族的 `LDF`/`KRG` 做敏感性分析。
   - **根治**：找到 DMS149 / ProCAR2 当年用的质粒。
   - ✅ **新方案降低了这个风险**：膜钉核心后，深度由疏水核心定义，不再由提交窗口定义。
2. **DeepTMHMM 未实测。** 且对 31 aa 孤立肽，HMM 可能判不出跨膜段 —— 需要足够长的侧翼上下文，
   而这依赖上一条。先用本地 `tmhmm.py` 验证思路。
3. **优化目标待定**：单纯最大化表面表达，还是「保表达且不破坏三聚化」？
   后者本数据测不到（库不突变界面；流式对寡聚化是盲的）。

---

## 6. 目录 / Layout

```
00_env/rebuild_envs.sh          一键重建两个 conda 环境
01_hessa_dstbl/
    score_dgpred.py             dgpred 客户端（含 selftest 回归测试）+ 全库变体构建
    dgpred_cache.json           结果缓存，重跑零请求
    dgpred_single_subs_full.csv 115 个单替换
    dgpred_all_full.csv         1405 个全库变体
02_esm/
    score_esm.py                ESM-2 / ESM-1v masked-marginal，支持多模型对比
    run_esm_gpu.slurm           A30 提交脚本（650M + 3B + ESM-1v×5 一次跑完）
03_thermompnn/ThermoMPNN/       自带权重；analysis/custom_inference.py 做饱和突变扫描
04_rosettamp/
    build_helix.pml             PyMOL 建理想螺旋
    orient_to_membrane.py       定向到膜坐标（含几何自检输出）
    procar2_tm_mem.{pdb,span}   膜坐标结构 + span 文件
    test_franklin.xml           franklin2019 打分验证
05_topology/tmhmm.py/           本地 TMHMM 重实现
10_benchmark/
    benchmark.py                热图层面评估（天花板 + 基线参考线）
    benchmark_fulllib.py        全库聚合量评估
    benchmark_correlations.csv  / fulllib_dgpred_vs_exp.csv
data/
    make_reference.py           冻结实验参考 + 计算噪声天花板
    construct.json              序列与编号的唯一真相源
    exp_heatmap_single_subs.csv 实验参考热图
    exp_noise_ceiling.csv       噪声天花板
logs/                           安装与运行日志
```

---

## 7. 下一步 / Next

按 `../MODELING-PLAN.md` §6 的阶段推进。**P0 是关键的第一步**：

> 用半天时间、零新工具，实现「膜钉核心的深度模型」+ 电荷/拓扑 + 疏水失配，
> 检验 §1.2 的支点假说。
> **判据：若 rho 超不过电荷基线 0.183，说明深度假说错了，停下重想，不往下投入。**
