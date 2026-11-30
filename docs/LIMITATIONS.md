# Limitations

## What the biochemical labels measure

The catalytic endpoint is source-defined strong inhibition around 100 nM. Early patents report activity bins with strict inequalities. Later assays use their own threshold conventions. Numerical surrogates in ChEMBL cannot recover exact IC50 values from interval-only sources. Selectivity in the cofactor track is the measured MTA–SAM activity difference under paired biochemical conditions. Cellular selectivity, exposure and clinical activity were outside these assays. [Catalytic data card](DATA_CARD.md) · [Cofactor data card](../v2/docs/DATA_CARD.md)

## A held-out family changes several variables at once

Patent source, scaffold, chemical series, assay format, cofactor concentration and publication date change together. The catalytic training, validation and test conditions used 75 nM, 10 µM and approximately 1 µM SAM, respectively. The test family contained a narrow optimization series. The locked threshold recalled only 2/69 positives. These observations support a transfer failure on this family. They cannot isolate the causal effect of any one assay or chemistry change. [Catalytic results and error analysis](../reports/RESULTS.md)

The first-generation scaffold bootstrap resamples scaffolds within one held-out patent family. It does not measure uncertainty across future families. The original source audit establishes public-by dates with incomplete evidence about first disclosure of individual compound–label pairs. Unlabeled overlap with the molecular encoder’s pretraining corpus is unknown. [Catalytic model card](MODEL_CARD.md)

## Comparing 2D and 3D representations

The achiral encoder drops stereochemical distinctions, including some pairs with different activity labels. The chiral hybrid changes both representation and pocket features relative to the achiral baseline. On 98 paired compounds, its AP difference against achiral 2D was +0.0952 [−0.0011, +0.1991]. The interval crosses zero. The paired ROC-AUC difference was +0.1214 [+0.0121, +0.2355], and the continuous selectivity concordance difference was +0.1231 [+0.0462, +0.2125]. These are distinct endpoints. [Cofactor results](../v2/reports/RESULTS.md)

Docking uses rigid, pre-2023 receptor structures. The cofactor-dependent Phe327 and Glu435 geometries can distinguish incompatible poses, but a static score omits induced fit, receptor dynamics and other contributions to binding free energy. A zero-shot energy separation describes the scoring model, not a measured affinity difference. [Structural model card](../v2/docs/MODEL_CARD.md)

## Assay-specific errors and the boundary of replay

The pooled potency endpoint combines journal series with different mechanisms. Chiral within-assay ranking yielded 0.5791 AP, versus 0.4488 for the 3D hybrid. The SAM counter-screen CHEMBL6157149 tested compounds deliberately modified to lose SAM-state potency, while ring-opened nucleosides showed a different error pattern. Per-assay rankings and the paired selectivity track provide the context needed to read pooled screening enrichment. [Per-assay breakdown](../v2/reports/RESULTS.md)

Public CPU replay verifies sealed inputs and recomputes metrics from saved predictions. Rebuilding the cohort or retraining the encoder also needs original archives, reviewed transcriptions, pinned weights and the recorded runtime. For source reconstruction, set `PRMT5_RECON_DIR` to the restored directory containing `v1_activity_ledger.csv` and `v1_extract/`. The benchmark evaluates retrospective ranking. Prospective wet-lab hit discovery, ADMET and therapeutic efficacy remain untested. [Reproducibility guide](REPRODUCIBILITY.md)
