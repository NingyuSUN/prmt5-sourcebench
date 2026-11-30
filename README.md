<h1 align="center">
  <img src="docs/assets/hero-overview.svg" width="100%"
       alt="PRMT5 SourceBench benchmarks inhibitor transfer across patents, scaffolds, and generations. The model combining chirality and 3D cofactor-state pockets reaches 0.6552 average precision on cofactor selectivity." />
</h1>

<p align="center">
  <a href="https://github.com/NingyuSUN/prmt5-sourcebench/actions/workflows/validate.yml"><img src="https://img.shields.io/github/actions/workflow/status/NingyuSUN/prmt5-sourcebench/validate.yml?branch=main&amp;label=CI&amp;labelColor=03522D&amp;style=flat-square" alt="Benchmark validation" /></a>
  <a href="docs/REPRODUCIBILITY.md"><img src="https://img.shields.io/badge/replay-CPU-197A56?labelColor=03522D&amp;style=flat-square" alt="CPU scoring replay" /></a>
  <a href="v2/receipts/prediction_seal.json"><img src="https://img.shields.io/badge/predictions-SHA--256-03522D?labelColor=03522D&amp;style=flat-square" alt="SHA-256 prediction seal" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/code-MIT-197A56?labelColor=03522D&amp;style=flat-square" alt="MIT code license" /></a>
</p>

<p align="center"><strong>English</strong> | <a href="README.zh-CN.md">简体中文</a></p>

PRMT5 SourceBench traces activity labels back to patent and journal assays,
holds out source families and scaffolds, and locks model choices before test scoring.
On held-out chemistry, a fine-tuned molecular encoder fell below prevalence on the catalytic patent,
while a chiral model with cofactor-specific pocket geometry recovered **16 of the top 20** as MTA-selective compounds.

## Key Findings

| Held-out task | Reported result | Reference or interpretation |
|---|---|---|
| Catalytic patent transfer · 246 parents | Partially fine-tuned MoLFormer **0.2553 AP**, 2/25 top hits | Constant prevalence **0.2805 AP**, 7.01 top hits expected at random |
| MTA vs SAM selectivity · 98 paired compounds | Chiral 2D + 3D **0.6552 AP** [0.4992, 0.7976] | Achiral 2D **0.5600 AP**, prevalence **0.4490** |
| Continuous cofactor selectivity | **+0.1231** concordance index [+0.0462, +0.2125] | Paired difference, chiral 2D + 3D vs achiral 2D |
| Biochemical potency · 182 compounds | Chiral within-assay ranker **0.5791 AP**, **20/25** top hits | **2.55×** enrichment over random at this screening depth |

AP is average precision. The paired cofactor endpoint requires ≥3.16× MTA selectivity.
The later potency endpoint uses biochemical IC50 or Ki ≤100 nM. Each has its own prevalence.
Intervals are 95% scaffold-bootstrap intervals.
[Catalytic results](reports/RESULTS.md) · [Cofactor and potency results](v2/reports/RESULTS.md)

<details>
<summary>View the held-out catalytic patent result, including the prevalence reference and top-25 screening yield</summary>

![Catalytic patent transfer across the frozen models, including average precision and screening yield](reports/figures/benchmark.png)

</details>

## 30-Second Reproduction Quickstart

Start from the repository root with Python 3.12. The CPU replays read the released predictions
and recompute the published metrics and scaffold-bootstrap summaries.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements/baseline.txt
python -m pip install pytest pyyaml pandas
python scripts/reproduce_metrics.py --root . --output-dir outputs/replay_catalytic
python v2/scripts/evaluate_locked.py --root v2 --output-dir outputs/replay_cofactor_3d
```

Use new output directories for each run. Inspect `verification.json` in the catalytic output
and `final_metrics_v2.json` in the cofactor output. [Replay contract](docs/PUBLIC_SCORING_REPLAY.md)

## Benchmark Design

- **Recover the source endpoint.** The curated corpus spans 1,514 unique parent structures.
  Patent activity bins retain their original inequalities, and journal assays keep their
  cofactor conditions. [Catalytic data card](docs/DATA_CARD.md) · [Cofactor data card](v2/docs/DATA_CARD.md)
- **Represent the binding site.** A common coordinate frame aligns 13 human PRMT5 co-crystals.
  Only receptor structures released before the benchmark cutoff supply features for scoring later compounds.
  [Structural protocol](v2/docs/PROTOCOL.md)
- **Keep chemistry and publications apart.** Check parent identity, nonisomeric connectivity,
  Murcko scaffold and source family across train, validation and test.
  [Cohort split manifest](v2/manifests/cohort_split_manifest.json)
- **Evaluate the intended use.** Average precision measures enrichment near the top of the list.
  Within-assay concordance asks whether the model orders compounds correctly within an assay.
  [Model card and endpoints](v2/docs/MODEL_CARD.md)

## Where Transfer Breaks Down

The catalytic holdout is a single patent family with a narrow chemical series and changed
assay conditions. Its scaffold interval describes uncertainty within that family.
On the later pooled potency task, the 3D hybrid reached **0.4488 AP**, below the chiral
ranker’s **0.5791**. Pocket information was most useful for the paired cofactor question.
[Per-assay analysis](v2/reports/RESULTS.md) · [Methodological limitations](docs/LIMITATIONS.md)

## Documentation & Artifacts

| Resource | Entry point |
|---|---|
| Model cards | [Catalytic encoder](docs/MODEL_CARD.md) · [3D hybrid and pairwise ranker](v2/docs/MODEL_CARD.md) |
| Full results reports | [Catalytic transfer](reports/RESULTS.md) · [Cofactor selectivity and potency](v2/reports/RESULTS.md) |
| Source audit | [Data and provenance](data/README.md) · [Frozen model selection](manifests/final_selection_lock.json) |
| Reproduction | [CPU replay instructions](docs/REPRODUCIBILITY.md) · [Locked scoring protocol](docs/PROTOCOL.md) |
| Limitations | [Patent transfer, assay conditions and static docking](docs/LIMITATIONS.md) |
| Chinese README | [简体中文](README.zh-CN.md) |
| Citation | [Repository citation metadata](CITATION.cff) |

Code and original documentation use the [MIT license](LICENSE). ChEMBL-derived tables and
curated crosswalks use [CC BY-SA 3.0](data/LICENSE.md). PDB coordinates are available
under CC0 1.0. [PDB notice](v2/.licenses/pdb_database_LICENSE.txt) · [Third-party notices](THIRD_PARTY_NOTICES.md)
