# ATAC-only Pipeline - Dataset Configuration

Per-dataset config files live **outside this repository** to keep user-specific
paths out of version control. This directory is intentionally empty.

## Quick Start

### 1. Configure cluster settings (once)

```bash
# Run from the repo root:
cp atac_only/submit_settings.template.sh atac_only/submit_settings.sh
```

That repo-local `atac_only/submit_settings.sh` is the default. You can also keep the settings file elsewhere and pass it with `atac_only/submit_datasets.sh --settings /path/to/atac_submit_settings.sh`.

Edit your chosen settings file — set `CONFIGS_DIR` to a folder outside the repo:
```bash
CONFIGS_DIR=/path/to/your/configs/atac_only
```

### 2. Create one config per dataset

```bash
mkdir -p /path/to/your/configs/atac_only/E7.5_rep1
cp atac_only/R/config_template.R /path/to/your/configs/atac_only/E7.5_rep1/config.R
```

Edit each `config.R` with dataset-specific values:
- `SAMPLE_NAME`
- `INPUT_SEURAT_SPLITS` — path to Seurat `.rds` from combined pipeline step 2
- `BASE_OUTPUT_DIR`, `BASE_RESULTS_DIR`
- `SPECIES` — `"mouse"` or `"human"`
- `HVG_GENE_FILE` / `RANDOM_GENE_FILE`

### 3. Submit

```bash
cd atac_only/
./submit_datasets.sh --dry-run   # preview first
./submit_datasets.sh             # submit all datasets

# Or use an external settings file
./submit_datasets.sh --settings /path/to/atac_submit_settings.sh --dry-run
```

## Expected layout (outside repo)

```
CONFIGS_DIR/
├── E7.5_rep1/
│   └── config.R
└── T_Cells/
    └── config.R
```

## Important Notes

- The ATAC-only pipeline **requires combined pipeline steps 1-2** to have run first
  (produces the Seurat object with splits and target gene lists).
- Each dataset runs its 4 steps serially (SLURM dependency chain).
- Different datasets run in parallel (independent job chains).

## Pipeline Steps (serial per dataset)

| Step | Name | Description |
|------|------|-------------|
| 1 | Metacell Creation | LSI-based kNN smoothing |
| 2 | Feature Extraction | Peak accessibility features per target gene |
| 3 | Linear Models | Ridge, Lasso, Elastic Net, Random Forest |
| 4 | Neural Network | Feed-forward NN with optional grid search |
