# Combined (RNA+ATAC) Pipeline - Dataset Configuration

Per-dataset config files live **outside this repository** to keep user-specific
paths out of version control. This directory is intentionally empty.

## Quick Start

### 1. Configure cluster settings (once)

```bash
# Run from the repo root:
cp combined/submit_settings.template.sh combined/submit_settings.sh
```

That repo-local `combined/submit_settings.sh` is the default. You can also keep the settings file elsewhere and pass it with `combined/submit_datasets.sh --settings /path/to/combined_submit_settings.sh`.

Edit your chosen settings file — set `CONFIGS_DIR` to a folder outside the repo:
```bash
CONFIGS_DIR=/path/to/your/configs/combined
```

### 2. Create one config per dataset

```bash
mkdir -p /path/to/your/configs/combined/E7.5_rep1
cp combined/R/config_template.R /path/to/your/configs/combined/E7.5_rep1/config.R

mkdir -p /path/to/your/configs/combined/T_Cells
cp combined/R/config_template.R /path/to/your/configs/combined/T_Cells/config.R
```

Edit each `config.R` with dataset-specific values:
- `SAMPLE_NAME`
- `INPUT_MTX`, `INPUT_FEATURES`, `INPUT_BARCODES`, `INPUT_FRAGMENTS`
- `BASE_OUTPUT_DIR`, `BASE_RESULTS_DIR`
- `SPECIES` — `"mouse"` or `"human"`
- `DIM_REDUCTION_METHOD`
- `HVG_GENE_FILE` / `RANDOM_GENE_FILE`

Target gene behavior:
- Set `HVG_GENE_FILE` / `RANDOM_GENE_FILE` to pre-defined files when reproducing a published analysis.
- Leave either path blank to have combined step 2 run `02b_select_target_genes.R` automatically and use the generated file(s).

### 3. Submit

```bash
cd combined/
./submit_datasets.sh --dry-run   # preview first
./submit_datasets.sh             # submit all datasets

# Or use an external settings file
./submit_datasets.sh --settings /path/to/combined_submit_settings.sh --dry-run
```

## Expected layout (outside repo)

```
CONFIGS_DIR/
├── E7.5_rep1/
│   └── config.R
├── E7.5_rep2/
│   └── config.R
└── T_Cells/
    └── config.R
```

The dataset name (subdirectory name) is used for SLURM job names and log directories.

## Pipeline Steps (serial per dataset)

| Step | Name | Description |
|------|------|-------------|
| 1 | Quality Control | Cell/gene filtering on RNA + ATAC metrics |
| 2 | Data Splitting | Stratified train/val/test + automatic target gene selection when needed |
| 3 | Metacell Creation | kNN smoothing (PCA+LSI, WNN, MultiVI, or scVI+PeakVI) |
| 4 | Feature Extraction | Gene-specific feature matrix (peaks + expression) |
| 5 | Linear Models | Ridge, Lasso, Elastic Net, Random Forest |
| 6 | Neural Network | Feed-forward NN with optional grid search |

## Python Autoencoder Steps (multivi / scvi_peakvi only)

If `DIM_REDUCTION_METHOD` is `multivi` or `scvi_peakvi`, run these manually
before Step 3:
1. `Rscript combined/R/03b_export_to_mudata.R`
2. `python combined/python/train_autoencoders.py`

Then resume from step 3: `./submit_datasets.sh --start-step 3`
