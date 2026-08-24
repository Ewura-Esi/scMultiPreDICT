# Sensitivity Analysis

This directory documents sensitivity analysis runs for scMultiPreDICT.

There is no separate sensitivity template. The standard `config_template.R`
already encodes all parameter values into the output folder names
unconditionally — so every run is automatically self-documenting and
isolated regardless of which parameters you change.

---

## How It Works

At the bottom of every `config_template.R` (combined, rna_only, atac_only),
the output paths are always re-derived from the actual parameter values:

```
metacells/{SAMPLE}/{METHOD}/k{K}/
features_extracted/{SAMPLE}/{METHOD}/k{K}/w{W}kb_hvg{H}/
models/.../{SAMPLE}/{METHOD}/k{K}/w{W}kb_hvg{H}/
```

You set `K_NEIGHBORS`, `GENE_WINDOW_KB`, `N_HVG_FEATURES` — the folders
name themselves. Two configs with different values never collide.

Steps 1–2 outputs (`seurat_obj/`, `splits/`) are always shared across all
runs of the same dataset — they are independent of these parameters.

---

## Parameters Under Investigation

| Parameter | Config Variable | Default | Affects |
|-----------|----------------|---------|---------|
| k-NN neighbors for metacell smoothing | `K_NEIGHBORS` | 20 | Step 3+ |
| Genomic window around TSS (kb) | `GENE_WINDOW_KB` | 250 | Step 4+ |
| HVG expression features per gene | `N_HVG_FEATURES` | 1000 | Step 4+ |

---

## Running a Sensitivity Analysis Run

There is **one config file per dataset**. You do not create separate configs
per parameter combination. Instead, change the three parameters in your
dataset's config and re-run from the appropriate step.

1. If you haven't already, copy the template once for your dataset:

   ```bash
   SAMPLE_NAME="E7.5_rep1"          # replace with your dataset name
   CONFIGS_DIR="/path/to/configs"    # replace with your configs directory

   mkdir -p ${CONFIGS_DIR}/${SAMPLE_NAME}/
   cp combined/R/config_template.R ${CONFIGS_DIR}/${SAMPLE_NAME}/config.R
   # Edit ${CONFIGS_DIR}/${SAMPLE_NAME}/config.R:
   # Set SAMPLE_NAME, input paths, BASE_OUTPUT_DIR, BASE_RESULTS_DIR
   ```

2. Set the parameter values you want to test:

   ```r
   K_NEIGHBORS    <- 50    # Section 7
   GENE_WINDOW_KB <- 250   # Section 10
   N_HVG_FEATURES <- 1000  # Section 10
   ```

3. Point the pipeline to your config and run from the right step:

   ```bash
   export SCMULTIPREDICT_CONFIG=${CONFIGS_DIR}/${SAMPLE_NAME}/config.R

   # K_NEIGHBORS changed → re-run from step 3
   Rscript combined/R/03_metacell_creation_pca_lsi.R

   # Only GENE_WINDOW_KB or N_HVG_FEATURES changed → re-run from step 4
   Rscript combined/R/04_feature_extraction.R
   ```

4. The auto-load message confirms the exact output folders that will be used:

   ```
   [CONFIG] k = 50 | window = 250 kb | HVG features = 1000
   [CONFIG] Metacells : .../pca_lsi/k50/
   [CONFIG] Features  : .../pca_lsi/k50/w250kb_hvg1000/
   ```

---

## Step Reuse Strategy

| Parameter changed | Re-run from | Reuse |
|------------------|-------------|-------|
| `K_NEIGHBORS` | Step 3 | Steps 1–2 |
| `GENE_WINDOW_KB` | Step 4 | Steps 1–3 |
| `N_HVG_FEATURES` | Step 4 | Steps 1–3 |

---

## Config File Location

One config per dataset, stored outside the repo at a path of your choice:

```
/path/to/configs/
├── E7.5_rep1/
│   └── config.R    ← one file, change parameters between runs
├── E7.5_rep2/
│   └── config.R
└── T_Cells/
    └── config.R
```
