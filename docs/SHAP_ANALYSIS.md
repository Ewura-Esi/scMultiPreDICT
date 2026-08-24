# SHAP Analysis Workflow

This guide explains how to run SHAP analysis for the combined scRNA+scATAC
pipeline.

The main entry point is:

```bash
combined/submit_shap.sh
```

It submits one Slurm array task per target gene and can optionally submit a
dependent aggregate plotting job.

## Scripts

| Script | Purpose |
| --- | --- |
| `combined/R/07_shap_feature_importance.R` | Per-gene SHAP computation. RandomForest uses TreeSHAP for saved `ranger` models; DeepNN uses Python SHAP KernelExplainer. |
| `combined/R/08_aggregate_shap_results.R` | Aggregates per-gene SHAP outputs and makes dataset-level plots. |
| `combined/R/09_replot_shap_gene_results.R` | Replots existing per-gene SHAP results from saved SHAP files without recomputing SHAP. |
| `combined/submit_shap.sh` | Submit-settings-aware Slurm wrapper for compute, replot, and aggregate jobs. |
| `combined/slurm/run_shap.sbatch` | Per-gene SHAP compute array runner. |
| `combined/slurm/run_shap_replot.sbatch` | Per-gene plot-only array runner. |
| `combined/slurm/run_shap_aggregate.sbatch` | Aggregate runner. |

## Submit Settings

Use the same submit settings file used by the combined pipeline:

```bash
export SCMULTIPREDICT_SETTINGS=/path/to/combined_submit_settings.sh
```

The wrapper reads partition, conda environment, log root, and config root from
that file. It activates the configured conda environment when it needs to list
genes.

## RandomForest SHAP

RandomForest SHAP expects a saved `RandomForest`/`ranger` model in each gene's
`trained_models.rds`.

Default behavior is artifact-first:

```bash
--rf-retrain-if-missing FALSE
```

Use this for consistent production runs. If `trained_models.rds` is missing,
unreadable, or does not contain a saved RandomForest model, that gene fails
instead of being silently retrained.

Only use this fallback for debugging or rescue runs:

```bash
--rf-retrain-if-missing TRUE
```

That retrains only the failed gene's RandomForest from
`gene_specific_features.rds`; it does not rerun the full training pipeline.

## Peak Approach: HVG RandomForest

Example for one dataset:

```bash
SCMULTIPREDICT_SETTINGS=/path/to/combined_submit_settings.sh \
combined/submit_shap.sh \
  --datasets BMMC_CD8pos_T \
  --gene-set HVG \
  --backend random_forest \
  --rf-retrain-if-missing FALSE \
  --background 50 \
  --max-test-cells 100 \
  --top-n 30 \
  --array-concurrency 10 \
  --aggregate
```

Example for multiple datasets:

```bash
SCMULTIPREDICT_SETTINGS=/path/to/combined_submit_settings.sh \
combined/submit_shap.sh \
  --datasets E7.5_rep1,E8.0_rep1,E8.5_rep1,E8.75_rep1,PBMC_10K_D1_Tcells,PBMC_10K_D1_Bcell,PBMC_10K_D1_Mono,MOUSE_BRAIN_Neurons \
  --gene-set HVG \
  --backend random_forest \
  --rf-retrain-if-missing FALSE \
  --background 50 \
  --max-test-cells 100 \
  --top-n 30 \
  --array-concurrency 10 \
  --aggregate
```

## Bin Approach: HVG RandomForest

For genomewide 500 bp bins, add the feature arm:

```bash
--feature-arm bins_500bp_genomewide
```

Example:

```bash
SCMULTIPREDICT_SETTINGS=/path/to/combined_submit_settings.sh \
combined/submit_shap.sh \
  --datasets E7.5_rep1,E8.0_rep1,E8.5_rep1 \
  --gene-set HVG \
  --backend random_forest \
  --feature-arm bins_500bp_genomewide \
  --rf-retrain-if-missing FALSE \
  --background 50 \
  --max-test-cells 100 \
  --top-n 30 \
  --array-concurrency 10 \
  --aggregate
```

Bin outputs are kept separate from peak outputs by adding the feature-arm
subfolder under `w250kb_hvg1000`.

## DeepNN SHAP

Use:

```bash
--backend deepnn
```

DeepNN SHAP uses Python SHAP KernelExplainer and loads saved
`best_model.keras` models. It is usually slower than RandomForest TreeSHAP.

Example:

```bash
SCMULTIPREDICT_SETTINGS=/path/to/combined_submit_settings.sh \
combined/submit_shap.sh \
  --datasets BMMC_CD8pos_T \
  --gene-set HVG \
  --backend deepnn \
  --background 20 \
  --max-test-cells 50 \
  --nsamples auto \
  --top-n 30 \
  --array-concurrency 5 \
  --aggregate
```

## Plot-Only Reruns

Use `--plot-only` when SHAP values already exist and only plot styling changed.
This reruns plotting from saved SHAP outputs without recomputing SHAP.

```bash
SCMULTIPREDICT_SETTINGS=/path/to/combined_submit_settings.sh \
combined/submit_shap.sh \
  --datasets BMMC_CD8pos_T \
  --gene-set HVG \
  --backend random_forest \
  --plot-only \
  --top-n 30 \
  --array-concurrency 10 \
  --aggregate
```

Plot-only runs overwrite the normal figure files and write logs to the normal
SHAP log folder. They do not create a separate replot output folder.

## Running a Small Gene Subset

Use `--genes` for comma-separated genes:

```bash
combined/submit_shap.sh \
  --datasets E8.0_rep1 \
  --gene-set HVG \
  --backend random_forest \
  --genes Plac1,Apoc2,Sox6 \
  --rf-retrain-if-missing FALSE \
  --aggregate
```

Use `--gene-file` for a one-gene-per-line file:

```bash
combined/submit_shap.sh \
  --datasets E8.0_rep1 \
  --gene-set HVG \
  --backend random_forest \
  --gene-file /path/to/genes.txt \
  --aggregate
```

## Dry Runs

Always use `--dry-run` when checking dataset names or paths:

```bash
combined/submit_shap.sh \
  --datasets BMMC_Erythroblast,E8.5_CRISPR_T_WT,E8.5_CRISPR_T_KO \
  --gene-set HVG \
  --backend random_forest \
  --dry-run
```

## Output Folders

Peak SHAP results:

```bash
<BASE_RESULTS_DIR>/shap_analysis/<DATASET>/pca_lsi/k20/w250kb_hvg1000/RandomForest/HVG/
```

Peak SHAP figures:

```bash
<BASE_RESULTS_DIR>/figures/<DATASET>/pca_lsi/k20/w250kb_hvg1000/SHAP/RandomForest/HVG/
```

Bin SHAP results:

```bash
<BASE_RESULTS_DIR>/shap_analysis/<DATASET>/pca_lsi/k20/w250kb_hvg1000/bins_500bp_genomewide/RandomForest/HVG/
```

Bin SHAP figures:

```bash
<BASE_RESULTS_DIR>/figures/<DATASET>/pca_lsi/k20/w250kb_hvg1000/bins_500bp_genomewide/SHAP/RandomForest/HVG/
```

Aggregate outputs are stored in an `aggregated/` subfolder.

## Log Folders

Peak logs:

```bash
<LOG_BASE_DIR>/<DATASET>/shap_random_forest_HVG/
```

Bin logs:

```bash
<LOG_BASE_DIR>/<DATASET>/shap_random_forest_HVG_bins_500bp_genomewide/
```

## Checking Jobs

After submission, use the printed job IDs:

```bash
squeue -j <ARRAY_JOB_ID>,<AGGREGATE_JOB_ID> \
  -o '%.18i %.42j %.10T %.8M %.8l %.6D %R'
```

For accounting:

```bash
sacct -j <ARRAY_JOB_ID>,<AGGREGATE_JOB_ID> \
  --format=JobID,JobName%42,State,ExitCode,Elapsed -P
```

## Common Issues

### `trained_models.rds` Cannot Be Read

Symptoms:

```text
Error in readRDS(trained_models_path) : error reading from connection
Warning message:
In readRDS(trained_models_path) : lzma decoding result 10
```

This means the saved model artifact is not readable at the configured path. For
consistent production analysis, regenerate the affected model artifact from the
training step and rerun SHAP with:

```bash
--rf-retrain-if-missing FALSE
```

### RandomForest Model Is Not Saved

If `trained_models.rds` is readable but does not contain a saved RandomForest
fit, the RF SHAP run cannot use TreeSHAP from the saved artifact. Either
regenerate model artifacts with RandomForest saved, or use the explicit
gene-level fallback only for debugging:

```bash
--rf-retrain-if-missing TRUE
```

### Aggregate Folder Is Empty

Check whether per-gene jobs completed first. The aggregate job depends on the
array job and will be cancelled if any array task fails under `afterok`.
