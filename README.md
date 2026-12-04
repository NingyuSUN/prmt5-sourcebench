<h1 align="center">
  <img src="docs/assets/hero-overview.svg" width="100%"
       alt="PRMT5 SourceBench benchmarks inhibitor transfer across held-out patents, scaffolds, and cofactor generations: chiral 2D plus 3D cofactor-state pockets reach 0.6552 AP on MTA selectivity and 20/25 top-25 potency hits, whereas adapted MoLFormer scores 0.2553 AP on held-out catalytic patent transfer." />
</h1>

<p align="center">
  <a href="https://github.com/NingyuSUN/prmt5-sourcebench/actions/workflows/validate.yml"><img src="https://img.shields.io/github/actions/workflow/status/NingyuSUN/prmt5-sourcebench/validate.yml?branch=main&amp;label=CI&amp;labelColor=03522D&amp;style=flat-square" alt="Benchmark validation" /></a>
  <a href="docs/REPRODUCIBILITY.md"><img src="https://img.shields.io/badge/replay-CPU%20deterministic-197A56?labelColor=03522D&amp;style=flat-square" alt="CPU scoring replay" /></a>
  <a href="v2/receipts/prediction_seal.json"><img src="https://img.shields.io/badge/predictions-SHA--256%20sealed-03522D?labelColor=03522D&amp;style=flat-square" alt="SHA-256 prediction seal" /></a>
  <a href="requirements/baseline.txt"><img src="https://img.shields.io/badge/Python-3.12-197A56?labelColor=03522D&amp;style=flat-square" alt="Python 3.12" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/code-MIT-197A56?labelColor=03522D&amp;style=flat-square" alt="MIT code license" /></a>
</p>

<p align="center"><strong>English</strong> | <a href="README.zh-CN.md">简体中文</a> · <a href="v2/reports/RESULTS.md">v2 3D &amp; Potency Report</a> · <a href="reports/RESULTS.md">v1 Catalytic Report</a></p>

**PRMT5 SourceBench** is a zero-leakage medicinal chemistry and structural biophysics benchmark (`1,514` standardized parent structures audited from `17,697` `ChEMBL_37`/patent records plus `13` aligned human PRMT5 co-crystals) that seals model selections before scoring held-out scaffolds, source families, and inhibitor generations. Adding pre-2023 3D cofactor-pocket geometry (`PRMT5·MTA` vs `PRMT5·SAM`) to chiral 2D descriptors lifts `2024–2025` *J. Med. Chem.* MTA-cooperativity ranking to **`0.6552 AP`** (`16/20` top hits; paired ROC-AUC `p = 0.034`), whereas non-chiral fine-tuned `MoLFormer` falls below constant prevalence (`0.2553` vs `0.2805 AP`) on first-generation catalytic patent transfer.

## Headline Findings

| Held-out benchmark track | Top model &amp; primary result | Comparator &amp; mechanistic baseline |
|---|---|---|
| **v2 Track A · `PRMT5·MTA` vs `PRMT5·SAM` selectivity** (`98` paired `2024–2025` *J. Med. Chem.* compounds, ≥3.16× MTA cooperativity) | Chiral 2D + 3D pockets (`M2`): **`0.6552 AP`** `[0.4992, 0.7976]` · **`16/20`** top hits (`1.78×`) | Achiral 2D (`B1`) **`0.5600 AP`** · Zero-shot 3D (`P0`, no labels) **`0.5198 AP`** · Prevalence `0.4490` (paired ROC-AUC `+0.1214`, `p = 0.034`) |
| **v2 Track A · Continuous $\Delta\text{pActivity}$ concordance** (`3,421` censor-aware pairs) | Chiral 2D + 3D pockets (`M2`): **`0.6390` C-index** `[0.5130, 0.7326]` | **`+0.1231`** `[+0.0462, +0.2125]` over achiral 2D (`0.5159`, `p < 0.001`); zero-shot 3D (`P0`) reaches `0.5554` |
| **v2 Track B · Cross-document potency** (`182` `2024–2025` journal compounds, `IC50`/`Ki ≤ 100 nM`) | Chiral 2D + pairwise `XGBRanker` (`M1`): **`0.5791 AP`** `[0.3641, 0.7456]` · **`20/25`** top hits (`2.55×`) | Achiral 2D (`B1`) **`0.5638 AP`** (`0.5043` within-assay C-index) · Prevalence `0.3132` |
| **v2 Track B · Static 3D pocket boundary** (`M2` pooled vs chiral nucleosides) | Chiral nucleosides (`CHEMBL5544428`): **`0.7181 AP`** vs `0.3808` (`B1`, $\rho = +0.5230$) | Pooled `M2` **`0.4488 AP`** (`0.4668` C-index) penalized on `PRMT5·SAM` counter-screen (`CHEMBL6157149`) |
| **v1 · Catalytic patent transfer** (`246` parents in `1` held-out `2021` patent family) | Partially fine-tuned `MoLFormer`: **`0.2553 AP`**, `2/25` top hits (`2/69` recall) | Constant prevalence **`0.2805 AP`** (`7.01` random hits); THIQ steric cliffs &amp; `133×` `[SAM]` assay drift |

Intervals are 2,000-draw paired Murcko scaffold-bootstrap 95% confidence intervals. Every track enforces zero overlap across isomeric SMILES, nonisomeric connectivity, Murcko scaffolds, and publication/patent families ([v2 results](v2/reports/RESULTS.md) · [v1 results](reports/RESULTS.md) · [limitations](docs/LIMITATIONS.md)).

<details>
<summary>View experimental co-crystal steric-switch orthants (v2) and held-out catalytic transfer chart (v1)</summary>

![Experimental co-crystal 3D steric-switch orthants across 13 human PRMT5 structures and zero-shot physics separation](v2/reports/figures/fig1_cofactor_steric_switch.png)

![Held-out catalytic patent transfer across frozen models, prevalence reference, and top-25 screening yield](reports/figures/benchmark.png)

</details>

## 30-Second Quickstart

Run from the repository root with Python 3.12 on CPU (no GPU, external weights, or network credentials needed):

```bash
python3.12 -m venv .venv && source .venv/bin/activate
python -m pip install -q -r requirements/baseline.txt pytest pyyaml pandas
python scripts/reproduce_metrics.py --root . --output-dir outputs/replay_catalytic
python v2/scripts/evaluate_locked.py --root v2 --output-dir outputs/replay_cofactor_3d
pytest v2/tests -q
```

Expected stdout verification (both scripts verify SHA-256 bindings and refuse to overwrite non-empty directories):

```text
{"status": "PUBLIC_SAVED_PREDICTION_REPLAY_VERIFIED", ..., "all_metric_and_draw_values_matched": true, "n": 246, "bootstrap_draws": 2000}
=== STAGE 3 LOCKED TEST EVALUATION COMPLETE ===
Track A (y_coop_3x AP): {'B0': 0.449, 'P0': 0.5198, 'B1': 0.56, 'M1': 0.5951, 'M2': 0.6552}
Track A (y_coop_10x AP): {'B0': 0.2143, 'P0': 0.2095, 'B1': 0.1862, 'M1': 0.2172, 'M2': 0.2319}
Track B (Pooled AP): {'B0': 0.3132, 'B1': 0.5638, 'M1': 0.5791, 'M2': 0.4488}
20 passed
```

Always pass a fresh `--output-dir` for each replay run (`verification.json` and `final_metrics_v2.json` are written atomically).

<details>
<summary>Run full v1 source, encoder, and receipt-chain unit suites</summary>

```bash
python -m pip install -q torch==2.6.0 --index-url https://download.pytorch.org/whl/cpu
python -m unittest discover -s scripts -p 'test_*.py' -v
python -m unittest discover -s tests -p 'test_*.py' -v
```

See [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md) and [docs/PUBLIC_SCORING_REPLAY.md](docs/PUBLIC_SCORING_REPLAY.md) for the complete replay contract.

</details>

## How SourceBench Works

| Stage | Module / Artifact | Leak-Free Biophysical &amp; Statistical Contract |
|---|---|---|
| **1. Source Audit &amp; Censoring** | [`v2/scripts/build_cohorts_m0.py`](v2/scripts/build_cohorts_m0.py) · [`data/README.md`](data/README.md) | Audits `17,697` `ChEMBL_37`/patent records into `1,514` standardized parents; retains `<`/`>`/`+++` inequality censoring bounds without fabricating exact `IC50` values. |
| **2. 3D Steric-Switch Frame** | [`v2/scripts/featurize_3d.py`](v2/scripts/featurize_3d.py) · [`v2/manifests/pdb_receptors.json`](v2/manifests/pdb_receptors.json) | Aligns `13` human PRMT5 co-crystals (`331` $C_\alpha$, RMSD `0.41–0.77 Å` on `4X61`) across 3 mutually exclusive orthants (`PRMT5·SAM + THIQ` vs `PRMT5·MTA` swung-in `Phe327` ~`4.5 Å` vs SAM-pocket nucleosides); quarantines all post-2023 PDBs from featurization and AutoDock Vina docking. |
| **3. 4-Axis Split &amp; Seal Chain** | [`v2/manifests/cohort_split_manifest.json`](v2/manifests/cohort_split_manifest.json) · [`v2/receipts/prediction_seal.json`](v2/receipts/prediction_seal.json) | Zero train/val/test overlap on chiral parent, nonisomeric connectivity, Murcko scaffold, and source family; quarantines v1's `246` test parents ([`v1_sk_quarantine.json`](v2/manifests/v1_sk_quarantine.json)) and SHA-256-seals test predictions before label access. |
| **4. Dual-Track &amp; Patent Eval** | [`v2/scripts/evaluate_locked.py`](v2/scripts/evaluate_locked.py) · [`scripts/reproduce_metrics.py`](scripts/reproduce_metrics.py) | Scores top-$k$ AP enrichment, censor-aware $\Delta\text{pActivity}$ and within-assay concordance, `[SAM]` threshold drift, and 2,000 paired scaffold resamples entirely on CPU. |

## Documentation &amp; Artifacts

| Resource | Entry point |
|---|---|
| v2 3D &amp; potency benchmark | [v2 overview](v2/README.md) · [Full v2 results](v2/reports/RESULTS.md) · [Protocol](v2/docs/PROTOCOL.md) · [Data card](v2/docs/DATA_CARD.md) · [Model card](v2/docs/MODEL_CARD.md) |
| v1 catalytic patent benchmark | [Full v1 results](reports/RESULTS.md) · [Protocol](docs/PROTOCOL.md) · [Data card](docs/DATA_CARD.md) · [Model card](docs/MODEL_CARD.md) |
| Sealed receipts &amp; provenance | [v1 selection lock](manifests/final_selection_lock.json) · [v2 protocol freeze](v2/receipts/protocol_freeze.json) · [v2 prediction seal](v2/receipts/prediction_seal.json) · [Sanitization addendum](v2/receipts/public_sanitization_addendum.json) |
| Reproducibility &amp; scope | [CPU replay guide](docs/REPRODUCIBILITY.md) · [Methodological limitations](docs/LIMITATIONS.md) · [简体中文 README](README.zh-CN.md) · [Citation](CITATION.cff) |

## Scope &amp; License

Retrospective computational benchmark only; no prospective wet-lab hit validation, cellular efficacy, or clinical claims are made ([limitations](docs/LIMITATIONS.md)). Code and original documentation: [MIT](LICENSE). ChEMBL-derived bioactivity tables and crosswalks: [CC BY-SA 3.0](data/LICENSE.md). PDB coordinates: CC0 1.0 ([PDB notice](v2/.licenses/pdb_database_LICENSE.txt) · [third-party notices](THIRD_PARTY_NOTICES.md)).
