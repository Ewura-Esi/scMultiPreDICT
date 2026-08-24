# Cross-Dataset Generalization

This guide describes the current way to run cross-dataset generalization in
`scMultiPreDICT`.

Cross-dataset generalization means:

1. Train or load a gene-specific model from one dataset.
2. Build the matching feature matrix in a second dataset.
3. Predict the same target gene in the second dataset.
4. Save per-gene metrics so within-dataset and cross-dataset performance can be
   compared.

The most important practical detail is feature compatibility. A saved model can
only be reused when the external dataset has the same predictor names and order
that the model was trained with. If that is not true, use `--model-mode refit`.

## Main Scripts

| Pipeline | Recommended launcher | Use case |
| --- | --- | --- |
| RNA-only | `rna_only/submit_cross_datasets.sh` | Cross-dataset RNA-only models |
| ATAC-only, existing features | `atac_only/submit_cross_datasets.sh` | Cross-dataset ATAC-only peak or bin models |
| ATAC-only, dense bins | `atac_only/submit_cross_datasets_bins_dense.sh` | Convenience launcher for `bins_500bp_genomewide` |
| ATAC-only, consensus peaks | `atac_only/submit_cross_dataset_peak_consensus.sh` | Build consensus peaks, extract features, then run cross-dataset models |
| Combined, existing features | `combined/submit_cross_datasets.sh` | Cross-dataset combined RNA + ATAC models |
| Combined, consensus peaks | `combined/submit_cross_dataset_peak_consensus.sh` | Build consensus peaks, extract combined features, then run cross-dataset models |

The old `phase1_*` and `phase2_*` scripts are not the preferred user-facing
entrypoints. They were development helpers for separating baseline/consensus
steps, but the clearer launchers above are the ones to use going forward.

## Model Mode

Use `--model-mode refit` when the source model should be trained again using the
shared feature space used for the cross-dataset comparison.

Use `--model-mode pretrained` only when the saved source model and the external
feature matrix have the same predictor names and order. This is usually most
realistic for fixed genome-wide bins. It is less safe for RNA-HVG and
peak-based models unless those features were deliberately made shared.

Recommended defaults:

| Pipeline | Recommended mode | Why |
| --- | --- | --- |
| RNA-only | `refit` | Each dataset may have its own HVG set, so saved models often do not match the external feature matrix. |
| ATAC-only dense bins | `pretrained` can work | Fixed genomic bins are stable across datasets if the same bin settings were used. |
| ATAC-only original peaks | `refit` | Replicate-specific peaks often do not align well. |
| ATAC-only consensus peaks | `refit` unless source models were trained on the same consensus peaks | Consensus peaks fix the peak-name mismatch, but pretrained reuse still requires matching saved-model features. |
| Combined dense bins | `refit` by default | ATAC bins may align, but RNA-HVG predictors can still differ. |
| Combined consensus peaks | `refit` by default | Consensus peaks align ATAC features, but RNA-HVG predictors still need to match for pretrained reuse. |

## RNA-Only

Use the RNA-only submitter directly.

```bash
bash rna_only/submit_cross_datasets.sh \
  --settings /path/to/rna_submit_settings.sh \
  --pairs E7.5_rep1:E7.5_rep2 \
  --gene-set HVG \
  --models linear,nn \
  --model-mode refit \
  --external-splits test \
  --run-label cross_dataset
```

For RNA-only, `refit` is the safer default. The pretrained mode is only valid if
the saved model features from the source dataset are available in the target
dataset in the same feature space.

## ATAC-Only Dense Bins

For the 500 bp genome-wide bin approach, use the dense-bin launcher.

```bash
bash atac_only/submit_cross_datasets_bins_dense.sh \
  --settings /path/to/atac_submit_settings.sh \
  --pairs E7.5_rep1:E7.5_rep2 \
  --gene-set HVG \
  --models linear,nn \
  --model-mode pretrained \
  --external-splits test \
  --run-label bins_pretrained
```

This is the main case where pretrained cross-dataset prediction is expected to
work cleanly, because both datasets can use the same fixed genomic bins around
each target gene.

## ATAC-Only Peak Consensus

For peak-based ATAC-only generalization across replicates, use consensus peaks.
This launcher builds the consensus peak BED, extracts features using that shared
peak universe, and then submits the cross-dataset model jobs.

```bash
bash atac_only/submit_cross_dataset_peak_consensus.sh \
  --settings /path/to/atac_submit_settings.sh \
  --pairs E7.5_rep1:E7.5_rep2 \
  --seurat-a /path/to/E7.5_rep1_seurat_obj_with_splits.rds \
  --seurat-b /path/to/E7.5_rep2_seurat_obj_with_splits.rds \
  --consensus-dir /path/to/results/scATAC_only/data/processed/consensus_peaks/E7.5_rep1_vs_E7.5_rep2 \
  --gene-set HVG \
  --models linear,nn \
  --model-mode refit \
  --external-splits test \
  --run-label peak_consensus
```

Use `--model-mode pretrained` here only if the source models were trained using
the same consensus-peak feature extraction. Otherwise, use `refit`.

## Combined Dense Bins

For combined RNA + ATAC cross-dataset generalization using fixed bins, use the
combined submitter and choose the bin feature arm.

```bash
bash combined/submit_cross_datasets.sh \
  --settings /path/to/combined_submit_settings.sh \
  --pairs E7.5_rep1:E7.5_rep2 \
  --feature-arm bins_500bp_genomewide \
  --gene-set HVG \
  --models linear,nn \
  --model-mode refit \
  --external-splits test \
  --run-label bins_cross_dataset
```

Pretrained mode is only appropriate if both the ATAC bin predictors and RNA
predictors match the saved source model.

## Combined Peak Consensus

For combined RNA + ATAC peak-based generalization, use the combined consensus
launcher. This should use the normal/base combined configs and settings, with
the consensus BED and output paths supplied by the wrapper at runtime.

```bash
bash combined/submit_cross_dataset_peak_consensus.sh \
  --settings /path/to/combined_submit_settings.sh \
  --pairs E7.5_rep1:E7.5_rep2 \
  --config-a /path/to/E7.5_rep1/config.R \
  --config-b /path/to/E7.5_rep2/config.R \
  --seurat-a /path/to/E7.5_rep1_seurat_obj_with_splits.rds \
  --seurat-b /path/to/E7.5_rep2_seurat_obj_with_splits.rds \
  --consensus-dir /path/to/results/scRNA_scATAC/data/processed/consensus_peaks/E7.5_rep1_vs_E7.5_rep2 \
  --gene-set HVG \
  --models linear,nn \
  --model-mode refit \
  --external-splits test \
  --run-label peak_consensus
```

The wrapper handles consensus-specific overlays, so separate permanent
`*_consensus/config.R` files are not required for the normal run.

## Results And Logs

Cross-dataset model outputs are written under each pipeline's
`results/models/CROSS_DATASET` tree.

Typical result layout:

```text
<BASE_RESULTS_DIR>/models/CROSS_DATASET/
  <train_dataset>_to_<test_dataset>/
    <model>/
      <feature_arm>/
        <run_label>/
          mode_<model_mode>/
            <gene_set>/
              all_genes_cross_dataset_metrics.csv
              predictions/
              models/
```

For ATAC-only logs, the log tree is:

```text
<LOG_BASE_DIR>/cross_dataset_atac_only/
  <train_dataset>_to_<test_dataset>/
    <feature_arm>/
      <model>/
        <run_label>/
```

For non-refit ATAC-only runs, future logs include the mode folder:

```text
<LOG_BASE_DIR>/cross_dataset_atac_only/
  <train_dataset>_to_<test_dataset>/
    <feature_arm>/
      <model>/
        <run_label>/
          mode_pretrained/
```

This avoids confusion when a `refit` and `pretrained` run use the same feature
arm and run label.


## How To Interpret The Runs

Within-replicate, across-replicate comparisons ask whether models learned
reproducible biology or replicate-specific technical structure.

Across-timepoint comparisons ask whether regulatory relationships learned at one
developmental stage transfer to another stage.

WT-to-KO comparisons ask where a model trained on wildtype biology fails under
perturbation. Genes with large KO residuals are candidate downstream targets or
genes whose regulatory context changed after perturbation.

The most useful summary statistics are:

1. Cross-dataset `R2`.
2. Within-dataset `R2`.
3. Generalization ratio: cross-dataset `R2` divided by within-dataset `R2`.
4. Signed residuals for perturbation comparisons.

## Quick Checks Before Submitting

Before using `pretrained`, confirm that the saved model features are compatible
with the external feature matrix. If not, switch to `refit`.

For peak-based ATAC runs, use consensus peaks across the two datasets. Otherwise,
the shared ATAC predictor count can collapse to zero or near zero.

For ATAC-only plotting, use `--feature-arm-filter` so dense bins and peak-based
models are summarized separately.

For Slurm errors about a missing partition, add the correct partition/account to
the relevant `*_submit_settings.sh` file before submitting.
