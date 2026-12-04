<h1 align="center">
  <img src="docs/assets/hero-overview.svg" width="100%"
       alt="PRMT5 SourceBench：面向专利、母核骨架与代际机制的跨源抑制剂迁移评测基准；手性二维加三维辅因子口袋物理在 MTA 协同选择性上达到 0.6552 AP，实验内成对排序在 Top-25 命中 20/25 个高活性分子。" />
</h1>

<p align="center">
  <a href="https://github.com/NingyuSUN/prmt5-sourcebench/actions/workflows/validate.yml"><img src="https://img.shields.io/github/actions/workflow/status/NingyuSUN/prmt5-sourcebench/validate.yml?branch=main&amp;label=CI&amp;labelColor=03522D&amp;style=flat-square" alt="Benchmark validation" /></a>
  <a href="docs/REPRODUCIBILITY.md"><img src="https://img.shields.io/badge/replay-CPU%20deterministic-197A56?labelColor=03522D&amp;style=flat-square" alt="CPU scoring replay" /></a>
  <a href="v2/receipts/prediction_seal.json"><img src="https://img.shields.io/badge/predictions-SHA--256%20sealed-03522D?labelColor=03522D&amp;style=flat-square" alt="SHA-256 prediction seal" /></a>
  <a href="requirements/baseline.txt"><img src="https://img.shields.io/badge/Python-3.12-197A56?labelColor=03522D&amp;style=flat-square" alt="Python 3.12" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/code-MIT-197A56?labelColor=03522D&amp;style=flat-square" alt="MIT code license" /></a>
</p>

<p align="center"><a href="README.md">English</a> | <strong>简体中文</strong> · <a href="v2/reports/RESULTS.zh-CN.md">v2 三维与跨文献报告</a> · <a href="reports/RESULTS.zh-CN.md">v1 催化专利报告</a></p>

**PRMT5 SourceBench** 是零泄漏、SHA-256 封存的药物化学与结构生物物理跨源迁移评测基准（溯源审计 `ChEMBL_37` 及专利／期刊原始记录 **`17,697`** 条，标准化 **`1,514`** 个唯一母核并叠合 **`13`** 个人源 PRMT5 共晶结构）。将手性二维表征与 2023 年前三维辅因子构象态口袋物理（`PRMT5·MTA` vs `PRMT5·SAM`）结合后，模型在 `2024–2025` *J. Med. Chem.* 独立配对分子上的 MTA 协同选择性平均精度提升至 **`0.6552 AP`**（Top-20 命中 `16/20`；配对 `ΔROC-AUC = +0.1214`, `p = 0.034`；`ΔAP = +0.0952`, `p = 0.053`），而第一代催化专利测试集上的部分微调 `MoLFormer`（`0.2553 AP`）低于阳性率常数参考（`0.2805 AP`）。

## 核心评测结果

| 独立测试赛道 | 最优模型与主终点指标 | 对照基线与机制解释 |
|---|---|---|
| **v2 Track A · `PRMT5·MTA` vs `PRMT5·SAM` 协同选择性**（`98` 个 `2024–2025` *J. Med. Chem.* 配对分子，≥3.16× 选择性） | 手性 2D + 3D 口袋（`M2`）：**`0.6552 AP`** `[0.4992, 0.7976]` · Top-20 **`16/20`** (`1.78×`) | 非手性 2D（`B1`）**`0.5600 AP`** · 零样本 3D（`P0`）**`0.5198 AP`** · 阳性率 `0.4490`（`p = 0.034` AUC，`p = 0.053` AP） |
| **v2 Track A · 连续 $\Delta\text{pActivity}$ 一致性**（`3,421` 个删失感知可比分子对） | 手性 2D + 3D 口袋（`M2`）：**`0.6390` C-index** `[0.5130, 0.7326]` | 相对 `B1`（`0.5159`）提升 **`+0.1231`** `[+0.0462, +0.2125]`（`p < 0.001`）；无标签零样本 `P0` 达 `0.5554` |
| **v2 Track B · 跨文献生化活性排序**（`182` 个 `2024–2025` 期刊分子，`IC50`/`Ki ≤ 100 nM`） | 手性 2D + 实验内成对 `XGBRanker`（`M1`）：**`0.5791 AP`** `[0.3641, 0.7456]` · Top-25 **`20/25`** (`2.55×`) | 非手性 2D（`B1`）**`0.5638 AP`**（实验内加权 C-index `0.5043`；`M1` 为 `0.4843`）· 阳性率 `0.3132` |
| **v2 Track B · 刚性三维对接边界**（汇总 vs 手性核苷系列） | 全手性开环核苷（`CHEMBL5544428`）：`M2` **`0.7181 AP`** vs `B1` `0.3808`（$\rho = +0.5230$） | `M2` 汇总 **`0.4488 AP`**（实验内 C-index `0.4668`），清晰界定反靶点筛选（`CHEMBL6157149`）的静态对接边界 |
| **v1 · 第一代催化口袋专利迁移**（`246` 个独立 `2021` 专利母核） | 部分微调 `MoLFormer`：**`0.2553 AP`**，Top-25 命中 `2/25`（阈值召回 `2/69`） | 低于常数参考 **`0.2805 AP`**（随机期望 `7.01`）；源于共享 `THIQ` 弹头位阻悬崖与 `133×` `[SAM]` 漂移 |

置信区间均为 **2,000 次配对 Bemis–Murcko 骨架自助法 95% 区间**；全部训练／验证／测试集在手性母核、去立体连接、Murcko 骨架与文献／专利家族四维零重叠（[v2 中文报告](v2/reports/RESULTS.zh-CN.md) · [v1 中文报告](reports/RESULTS.zh-CN.md) · [适用边界](docs/LIMITATIONS.md)）。

<details>
<summary>展开查看共晶三维位阻双开关正交构象图（v2）与第一代催化专利评测图（v1）</summary>

![13 个人源 PRMT5 共晶三维位阻双开关与零样本口袋物理分离](v2/reports/figures/fig1_cofactor_steric_switch.png)

![第一代催化口袋专利跨源排序与 Top-25 筛选命中对比](reports/figures/benchmark.png)

</details>

## 30 秒纯 CPU 快速复现

在仓库根目录使用 Python 3.12 即可纯 CPU 复现全部锁定指标与契约检验（无需 GPU、外部权重或联网凭证）：

```bash
python3.12 -m venv .venv && source .venv/bin/activate
python -m pip install -q -r requirements/baseline.txt pytest pyyaml pandas
python scripts/reproduce_metrics.py --root . --output-dir outputs/replay_catalytic
python v2/scripts/evaluate_locked.py --root v2 --output-dir outputs/replay_cofactor_3d
pytest v2/tests -q
```

预期标准输出（脚本自动校验 SHA-256 哈希链并拒绝覆盖非空目录）：

```text
{"status": "PUBLIC_SAVED_PREDICTION_REPLAY_VERIFIED", ..., "all_metric_and_draw_values_matched": true, "n": 246, "bootstrap_draws": 2000}
=== STAGE 3 LOCKED TEST EVALUATION COMPLETE ===
Track A (y_coop_3x AP): {'B0': 0.449, 'P0': 0.5198, 'B1': 0.56, 'M1': 0.5951, 'M2': 0.6552}
Track A (y_coop_10x AP): {'B0': 0.2143, 'P0': 0.2095, 'B1': 0.1862, 'M1': 0.2172, 'M2': 0.2319}
Track B (Pooled AP): {'B0': 0.3132, 'B1': 0.5638, 'M1': 0.5791, 'M2': 0.4488}
20 passed
```

<details>
<summary>运行完整 v1 溯源、MoLFormer 编码器与哈希链单元测试</summary>

```bash
python -m pip install -q torch==2.6.0 --index-url https://download.pytorch.org/whl/cpu
python -m unittest discover -s scripts -p 'test_*.py' -v
python -m unittest discover -s tests -p 'test_*.py' -v
```

完整复现说明与边界见 [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md) 与 [docs/PUBLIC_SCORING_REPLAY.md](docs/PUBLIC_SCORING_REPLAY.md)。

</details>

## 基准架构与防泄漏契约

| 阶段 | 核心脚本／清单 | 生物物理与统计防泄漏保证 |
|---|---|---|
| **1. 原始活性溯源与删失建模** | [`v2/scripts/build_cohorts_m0.py`](v2/scripts/build_cohorts_m0.py) · [`data/README.md`](data/README.md) | 核对 `17,697` 条 `ChEMBL_37`／专利表为 `1,514` 个标准母核，严格保留 `<`/`>`/`+++` 不等式删失边界，绝不伪造精确 `IC50`。 |
| **2. 共晶位阻双开关参考系** | [`v2/scripts/featurize_3d.py`](v2/scripts/featurize_3d.py) · [`v2/manifests/pdb_receptors.json`](v2/manifests/pdb_receptors.json) | 沿 `331` 个催化域 $C_\alpha$ 叠合 `13` 个共晶（RMSD `0.41–0.77 Å`），刻画 `Phe327` ~`4.5 Å` 摆动与 `SAM:CE`／`Glu435` 排斥；严格隔离 2023 年后晶体。 |
| **3. 四维隔离与前置封存** | [`v2/manifests/cohort_split_manifest.json`](v2/manifests/cohort_split_manifest.json) · [`v2/receipts/prediction_seal.json`](v2/receipts/prediction_seal.json) | 手性母核、去立体结构、Murcko 骨架与来源家族零重叠；永久隔离 v1 测试集（[`v1_sk_quarantine.json`](v2/manifests/v1_sk_quarantine.json)），接触标签前完成预测封存。 |
| **4. 确定性纯 CPU 重放** | [`v2/scripts/evaluate_locked.py`](v2/scripts/evaluate_locked.py) · [`scripts/reproduce_metrics.py`](scripts/reproduce_metrics.py) | 校验冻结哈希，重算 Top-$k$ 富集、删失感知 $C$-index、`[SAM]` 阈值漂移及 2,000 次配对骨架重抽样。 |

## 文档与证据索引

| 类别 | 入口链接 |
|---|---|
| v2 三维与跨文献基准 | [v2 概览](v2/README.zh-CN.md) · [中文结果](v2/reports/RESULTS.zh-CN.md) · [英文结果](v2/reports/RESULTS.md) · [研究方案](v2/docs/PROTOCOL.md) · [数据卡](v2/docs/DATA_CARD.md) · [模型卡](v2/docs/MODEL_CARD.md) |
| v1 催化口袋专利基准 | [中文结果](reports/RESULTS.zh-CN.md) · [英文结果](reports/RESULTS.md) · [研究方案](docs/PROTOCOL.md) · [数据卡](docs/DATA_CARD.md) · [模型卡](docs/MODEL_CARD.md) |
| 封存凭证与溯源清单 | [v1 选择锁](manifests/final_selection_lock.json) · [v2 方案冻结](v2/receipts/protocol_freeze.json) · [v2 预测封存](v2/receipts/prediction_seal.json) · [公开清洗补遗](v2/receipts/public_sanitization_addendum.json) |
| 复现指南与方法边界 | [CPU 复现说明](docs/REPRODUCIBILITY.md) · [方法局限性](docs/LIMITATIONS.md) · [English README](README.md) · [引用元数据](CITATION.cff) |

## 适用范围与许可协议

本仓库仅用于计算药理学回溯评测，不声称前瞻性湿实验命中验证、细胞疗效或临床转化结论（详见[方法局限性](docs/LIMITATIONS.md)）。代码与原创文档采用 [MIT 许可证](LICENSE)；`ChEMBL` 派生活性表遵循 [CC BY-SA 3.0](data/LICENSE.md)；PDB 晶体结构遵循 CC0 1.0（[PDB 声明](v2/.licenses/pdb_database_LICENSE.txt) · [第三方声明](THIRD_PARTY_NOTICES.md)）。
