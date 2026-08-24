# Multi-Dataset Pipeline Guide

This document explains how to run scMultiPreDICT across **multiple datasets in parallel**, with each dataset's steps running **serially** via SLURM dependency chains.

## Architecture Overview

```
For each dataset:   Step 1 → Step 2 → Step 3 → Step 4   (serial, via --dependency=afterok)

Across datasets:    Dataset A: [Step1 → Step2 → Step3 → Step4]
                    Dataset B: [Step1 → Step2 → Step3 → Step4]   (parallel, independent)
                    Dataset C: [Step1 → Step2 → Step3 → Step4]
```

Each dataset gets its own **config file** with dataset-specific paths and parameters. The orchestration script (`submit_datasets.sh`) submits all datasets, using SLURM's `--dependency=afterok:<job_id>` to enforce serial execution within each dataset while allowing all datasets to run independently in parallel.

## Directory Structure

```
rna_only/
  datasets/                        # Empty placeholder — configs live OUTSIDE the repo
    README.md
  slurm/
    run_step.sbatch                # Generic parameterized step runner
  submit_settings.template.sh     # Cluster settings template
  submit_settings.sh              # ← optional default location (copy from template)
  submit_datasets.sh              # Master orchestration script

atac_only/                         # Same structure
combined/                          # Same structure, 6 steps instead of 4
  slurm/
    run_step.sbatch
    run_step_python.sbatch         # For optional Python steps
```

Per-dataset configs live in an **external directory** (outside the repo), set via
`CONFIGS_DIR` in your chosen settings file:

```
CONFIGS_DIR/
  E7.5_rep1/
    config.R                       # ← you create these
  E7.5_rep2/
    config.R
  T_Cells/
    config.R
```

## Setup (per pipeline)

### 1. Configure Cluster Settings

```bash
cd rna_only/   # or atac_only/ or combined/
cp submit_settings.template.sh submit_settings.sh
```

That repo-local `submit_settings.sh` is the default. If you prefer, you can keep the file elsewhere and pass it with `--settings /path/to/file.sh` when you submit.

Edit your chosen settings file:
- `CONFIGS_DIR` — path to your external configs directory (outside the repo)
- `PARTITION` — your SLURM partition name
- `CONDA_ENV_R` — conda environment with R and Bioconductor
- `LOG_BASE_DIR` — where SLURM logs go
- `STEP_N_CPUS`, `STEP_N_MEM`, `STEP_N_TIME` — per-step resources

### 2. Generate Per-Dataset Configs (recommended)

Rather than hand-copying `config_template.R` and editing ~10 fields per dataset per
pipeline arm, add one row per dataset to a manifest and generate every `config.R`
(for combined + rna_only + atac_only) in one command. See
**[ADDING_DATASETS.md](ADDING_DATASETS.md)** for the full walkthrough. Short version:

```bash
cp configs/site_settings.template.R      configs/site_settings.R        # once per cluster/user
cp configs/datasets_manifest.template.csv configs/datasets_manifest.csv  # add a row per dataset
Rscript scripts/generate_configs.R --dry-run   # preview
Rscript scripts/generate_configs.R             # write config.R files under CONFIGS_DIR
```

This writes `CONFIGS_DIR/E7.5_rep1/config.R`, `CONFIGS_DIR/E7.5_rep2/config.R`, etc.
automatically — nothing further to do before `submit_datasets.sh` / `submit_all.sh`
can find them.

#### Manual alternative

You can still hand-copy the template per dataset if you'd rather edit everything
directly (e.g. one-off datasets, or config sections `generate_configs.R` doesn't
cover):

```bash
CONFIGS_DIR=/path/to/your/configs/combined   # or rna_only / atac_only
mkdir -p ${CONFIGS_DIR}/E7.5_rep1
cp combined/R/config_template.R ${CONFIGS_DIR}/E7.5_rep1/config.R
```

Edit the config with **dataset-specific** values:
- `SAMPLE_NAME` — unique identifier
- Input file paths
- `SPECIES` — `"mouse"` or `"human"`
- Output directories
- Target gene files

Target gene behavior:
- Set `HVG_GENE_FILE` / `RANDOM_GENE_FILE` to pre-defined files when reproducing an existing analysis.
- Leave either path blank to have combined step 2 run `02b_select_target_genes.R` automatically and use the generated file(s).

### 3. Submit

```bash
chmod +x submit_datasets.sh

# Preview what will happen (no jobs submitted)
./submit_datasets.sh --dry-run

# Submit all datasets
./submit_datasets.sh

# Submit specific datasets only
./submit_datasets.sh --datasets E7.5_rep1,T_Cells

# Start from a specific step (e.g., re-run models only)
./submit_datasets.sh --start-step 3

# Combine options
./submit_datasets.sh --datasets E7.5_rep1 --start-step 2 --stop-step 3

# Use a settings file outside the repo
./submit_datasets.sh --settings /path/to/combined_submit_settings.sh --dry-run
```

## How It Works

1. `submit_datasets.sh` reads `CONFIGS_DIR` from the selected settings file and scans for `CONFIGS_DIR/*/config.R`
2. For each dataset, it submits a chain of SLURM jobs:
   - Step 1 submitted normally
   - Step 2 submitted with `--dependency=afterok:<step1_job_id>`
   - Step 3 submitted with `--dependency=afterok:<step2_job_id>`
   - ...and so on
3. Each SLURM job runs `slurm/run_step.sbatch`, which:
   - Activates the conda environment
   - Runs `Rscript run_pipeline.R --config <dataset_config> --steps <N>`
4. All datasets are independent — if Dataset A fails at step 2, Datasets B and C continue

## Monitoring

```bash
# Check all your running/pending jobs
squeue -u $USER

# Check a specific dataset's jobs
squeue -u $USER -n "metacell_E7.5_rep1"

# View logs
tail -f ~/scMultiPreDICT_logs/rna_only/E7.5_rep1/metacell_12345.log

# Cancel all jobs for a dataset (cancel one, dependents auto-cancel)
scancel <any_job_id_in_chain>

# Cancel ALL your jobs
scancel -u $USER
```

## Pipeline Steps Reference

### Combined Pipeline (6 steps)
| Step | Name | Script |
|------|------|--------|
| 1 | Quality Control | R/01_quality_control.R |
| 2 | Data Splitting + target gene resolution | R/02_data_splitting.R |
| 3 | Metacell Creation | R/03_metacell_creation_*.R |
| 4 | Feature Extraction | R/04_feature_extraction.R |
| 5 | Linear Models (train + predict) | R/05_linear_tree_models.R |
| 6 | Neural Network (train + predict) | R/06_neural_network.R |

### RNA-only Pipeline (4 steps)
| Step | Name | Script |
|------|------|--------|
| 1 | Metacell Creation | R/03_metacell_creation.R |
| 2 | Feature Extraction | R/04_feature_extraction.R |
| 3 | Linear Models (train + predict) | R/05_linear_tree_models.R |
| 4 | Neural Network (train + predict) | R/06_neural_network.R |

### ATAC-only Pipeline (4 steps)
| Step | Name | Script |
|------|------|--------|
| 1 | Metacell Creation | R/03_metacell_creation.R |
| 2 | Feature Extraction | R/04_feature_extraction.R |
| 3 | Linear Models (train + predict) | R/05_linear_tree_models.R |
| 4 | Neural Network (train + predict) | R/06_neural_network.R |

## Backwards Compatibility

The original single-dataset workflow still works:
- Edit `config.R` directly
- Run `Rscript run_pipeline.R`

The new multi-dataset system is additive — it doesn't change any existing files.

## Cross-Pipeline Orchestration (submit_all.sh)

The RNA-only and ATAC-only pipelines depend on the **combined pipeline's step 2** output (Seurat splits and target gene lists). The `submit_all.sh` script at the repo root handles this dependency automatically:

```
COMBINED:  step1 → step2 → step3 → step4 → step5 → step6
                      ↓ (after step 2 completes)
RNA_ONLY:           rna1 → rna2 → rna3 → rna4
                      ↓ (after step 2 completes)
ATAC_ONLY:         atac1 → atac2 → atac3 → atac4
```

After combined step 2 finishes, three branches run **in parallel**: combined steps 3-6, RNA-only steps 1-4, and ATAC-only steps 1-4.

### Setup

1. Create `submit_settings.sh` for **each pipeline** you want to run, or prepare equivalent external settings files, setting `CONFIGS_DIR` to your external configs path
2. Create matching dataset configs in each pipeline's external `CONFIGS_DIR`:
   ```
   /your/configs/combined/E7.5_rep1/config.R
   /your/configs/rna_only/E7.5_rep1/config.R    ← optional
   /your/configs/atac_only/E7.5_rep1/config.R   ← optional
   ```
3. Run from the repo root:

```bash
./submit_all.sh --dry-run                  # Preview the full graph
./submit_all.sh                            # Submit everything
./submit_all.sh --pipelines combined,rna   # Skip ATAC
./submit_all.sh --datasets T_Cells         # Specific datasets only

# Use external settings files instead of repo-local submit_settings.sh files
./submit_all.sh \
  --combined-settings /path/to/combined_submit_settings.sh \
  --rna-settings /path/to/rna_submit_settings.sh \
  --atac-settings /path/to/atac_submit_settings.sh \
  --dry-run
```

**Important:** If a dataset has no config in the RNA-only or ATAC-only `CONFIGS_DIR`, that pipeline is automatically skipped for that dataset.

## Troubleshooting

**"No config.R files found"**: Check that `CONFIGS_DIR` is set correctly in the selected settings file and that each dataset has a `config.R` at `CONFIGS_DIR/DATASET_NAME/config.R`.

**"Settings file not found"**: Either copy `submit_settings.template.sh` to `submit_settings.sh`, or pass the file explicitly with `--settings` / `--combined-settings` / `--rna-settings` / `--atac-settings`.

**Job fails, rest of chain stays pending**: SLURM's `afterok` dependency means downstream jobs won't start if a predecessor fails. Fix the issue and resubmit from the failed step:
```bash
./submit_datasets.sh --datasets FAILED_DATASET --start-step FAILED_STEP_NUM
```

**Different resources per dataset**: Resource allocation is per-step (not per-dataset). If a specific dataset needs more memory, adjust the selected settings file to accommodate the largest dataset, or submit that dataset separately with modified settings.
