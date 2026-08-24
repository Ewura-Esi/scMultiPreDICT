# Output Directory Structure

## Overview

scMultiPreDICT organizes outputs into two separate base directories:

1. **`BASE_OUTPUT_DIR`**: Intermediate preprocessing outputs (Seurat objects, metacells, features)
2. **`BASE_RESULTS_DIR`**: Final analysis results (model outputs, figures)

Steps 1–2 (QC + splitting) produce **method-independent** outputs shared across all runs of
the same dataset. Steps 3+ produce **parameter-specific** outputs organized by dimensionality
reduction method and, for sensitivity analysis runs, by the parameter values used.

---

## Standard Run — Directory Hierarchy

```
${BASE_OUTPUT_DIR}/
│
├── seurat_obj/${SAMPLE}/                              # Step 1 — shared across all runs
│   ├── ${SAMPLE}_seurat_multiome_processed.rds
│   └── ${SAMPLE}_QC_plots.pdf
│
├── splits/${SAMPLE}/                                  # Step 2 — shared across all runs
│   ├── ${SAMPLE}_seurat_obj_with_splits.rds
│   ├── ${SAMPLE}_target_genes_hvg.txt
│   └── ${SAMPLE}_target_genes_random.txt
│
├── target_genes/${SAMPLE}/
│   └── target_genes_random_100.txt
│
├── latent_spaces/${SAMPLE}/                           # Python autoencoder step (multivi/scvi_peakvi)
│   ├── latent_multivi_all.csv
│   ├── latent_scvi_rna_all.csv
│   └── latent_peakvi_atac_all.csv
│
├── metacells/${SAMPLE}/${METHOD}/                     # Step 3 — e.g. pca_lsi/, wnn/
│   ├── smoothed_train.rds
│   ├── smoothed_val.rds
│   └── smoothed_test.rds
│
└── features_extracted/${SAMPLE}/${METHOD}/            # Step 4
    ├── HVG/
    │   ├── gene_specific_features.rds
    │   ├── gene_features_metadata.csv
    │   └── feature_extraction_params.rds
    └── Random_genes/
        ├── gene_specific_features.rds
        ├── gene_features_metadata.csv
        └── feature_extraction_params.rds


${BASE_RESULTS_DIR}/
│
├── models/
│   ├── LINEAR_AND_TREE_BASED/${SAMPLE}/${METHOD}/     # Step 5
│   │   ├── HVG/
│   │   │   └── ${GENE_NAME}/
│   │   │       ├── metrics.csv
│   │   │       ├── predictions_train.csv
│   │   │       ├── predictions_val.csv
│   │   │       ├── predictions_test.csv
│   │   │       ├── coefficients_ols.csv
│   │   │       ├── coefficients_ridge.csv
│   │   │       ├── coefficients_lasso.csv
│   │   │       ├── coefficients_enet.csv
│   │   │       ├── coefficients_top20.csv
│   │   │       ├── rf_importance.csv
│   │   │       └── analysis_metadata.csv
│   │   └── Random_genes/
│   │       └── ...
│   │
│   └── NEURAL_NETWORKS/${SAMPLE}/${METHOD}/${ARCHITECTURE}/   # Step 6
│       ├── HVG/
│       │   └── ${GENE_NAME}/
│       │       ├── metrics.csv
│       │       ├── predictions_train.csv
│       │       ├── predictions_val.csv
│       │       ├── predictions_test.csv
│       │       └── nn_model.keras
│       └── Random_genes/
│           └── ...
│
├── shap_analysis/${SAMPLE}/${METHOD}/
│
└── figures/${SAMPLE}/${METHOD}/
    ├── model_comparison.pdf
    ├── feature_importance.pdf
    └── results_summary.csv
```

---

## Sensitivity Analysis Runs — Directory Hierarchy

Sensitivity analysis runs extend the standard structure with two additional
subfolder levels derived automatically from the parameter values in the config.
Steps 1–2 outputs are **reused** (not re-run).

```
${BASE_OUTPUT_DIR}/
│
├── seurat_obj/${SAMPLE}/          # shared — never re-run for sensitivity analysis
├── splits/${SAMPLE}/              # shared — never re-run for sensitivity analysis
│
├── metacells/${SAMPLE}/${METHOD}/
│   ├── k20/                       # K_NEIGHBORS=20  (one folder per k value)
│   │   ├── smoothed_train.rds
│   │   ├── smoothed_val.rds
│   │   └── smoothed_test.rds
│   ├── k50/                       # K_NEIGHBORS=50
│   └── k100/
│
└── features_extracted/${SAMPLE}/${METHOD}/
    └── k20/                       # mirrors metacell k — features depend on which metacells were used
        ├── w250kb_hvg1000/        # GENE_WINDOW_KB=250, N_HVG_FEATURES=1000
        │   ├── HVG/
        │   └── Random_genes/
        ├── w500kb_hvg1000/        # window sensitivity
        ├── w250kb_hvg500/         # HVG count sensitivity
        └── w250kb_hvg2000/


${BASE_RESULTS_DIR}/
│
└── models/
    ├── LINEAR_AND_TREE_BASED/${SAMPLE}/${METHOD}/
    │   └── k20/
    │       ├── w250kb_hvg1000/
    │       │   ├── HVG/
    │       │   └── Random_genes/
    │       └── w500kb_hvg1000/
    │           └── ...
    │
    └── NEURAL_NETWORKS/${SAMPLE}/${METHOD}/${ARCHITECTURE}/
        └── k20/
            └── w250kb_hvg1000/
                └── ...
```

The folder names are derived automatically from the config — you set the numbers
and the path names itself. See `sensitivity_analysis/README.md` for details.

### Parameter → Folder Level Mapping

| Parameter | Config Variable | Folder level | Re-run from |
|-----------|----------------|-------------|-------------|
| k-NN neighbors | `K_NEIGHBORS` | `metacells/.../k{K}/` | Step 3 |
| Genomic window | `GENE_WINDOW_KB` | `features_extracted/.../w{W}kb_hvg{H}/` | Step 4 |
| HVG feature count | `N_HVG_FEATURES` | `features_extracted/.../w{W}kb_hvg{H}/` | Step 4 |

---

## Key Implementation Details

### Feature Storage Format

Features are stored in a single RDS file per gene set (not per-gene):

```r
# Load all features for HVG target genes
features <- readRDS("features_extracted/SAMPLE/pca_lsi/HVG/gene_specific_features.rds")

# Access specific gene data
names(features)  # Returns: c("Nanog", "Sox2", "Pou5f1", ...)

# Each gene contains split-specific data
features$Nanog$train$X      # Feature matrix (cells × features)
features$Nanog$train$y      # Target expression vector
features$Nanog$train$cells  # Cell identifiers
```

### Model Results Organization

Each target gene receives a dedicated results folder:

```r
metrics     <- read.csv("models/LINEAR_AND_TREE_BASED/SAMPLE/pca_lsi/HVG/Nanog/metrics.csv")
predictions <- read.csv("models/LINEAR_AND_TREE_BASED/SAMPLE/pca_lsi/HVG/Nanog/predictions_test.csv")
```

For sensitivity runs, the path includes the parameter subfolders:

```r
metrics <- read.csv("models/LINEAR_AND_TREE_BASED/SAMPLE/pca_lsi/k50/w250kb_hvg1000/HVG/Nanog/metrics.csv")
```

### Method-Specific Paths

The `${METHOD}` placeholder corresponds to `DIMRED_METHOD_SUFFIX` in the config:

| `DIM_REDUCTION_METHOD` | `${METHOD}` folder |
|------------------------|-------------------|
| `"pca_lsi"` | `pca_lsi` |
| `"wnn"` | `wnn` |
| `"scvi_peakvi"` | `scvi_peakvi` |
| `"multivi"` | `multivi` |

---

## Configuration

### Standard run — paths auto-derived in config.R

```r
BASE_OUTPUT_DIR  <- "/path/to/output/"
BASE_RESULTS_DIR <- "/path/to/results/"
DIM_REDUCTION_METHOD <- "pca_lsi"   # sets DIMRED_METHOD_SUFFIX

# Auto-derived (no manual editing needed)
OUTPUT_METACELLS_DIR <- file.path(BASE_OUTPUT_DIR, "metacells", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
OUTPUT_FEATURES_DIR  <- file.path(BASE_OUTPUT_DIR, "features_extracted", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
```

### Sensitivity run — parameter-encoded paths via override block

The sensitivity config template adds an override block at the bottom that
re-derives all parameter-specific paths after every variable is defined:

```r
K_NEIGHBORS    <- 50    # change this
GENE_WINDOW_KB <- 250   # change this
N_HVG_FEATURES <- 1000  # change this

# Override block (auto-constructs paths from the values above)
METACELL_PARAM_DIR <- paste0("k", K_NEIGHBORS)
FEATURE_PARAM_DIR  <- paste0("w", GENE_WINDOW_KB, "kb_hvg", N_HVG_FEATURES)

OUTPUT_METACELLS_DIR <- file.path(BASE_OUTPUT_DIR, "metacells",
                          SAMPLE_NAME, DIMRED_METHOD_SUFFIX, METACELL_PARAM_DIR)
OUTPUT_FEATURES_DIR  <- file.path(BASE_OUTPUT_DIR, "features_extracted",
                          SAMPLE_NAME, DIMRED_METHOD_SUFFIX, METACELL_PARAM_DIR, FEATURE_PARAM_DIR)
# (OUTPUT_SEURAT_DIR and OUTPUT_SPLITS_DIR are NOT overridden — shared)
```

---

## Summary

| Aspect | Standard run | Sensitivity run |
|--------|-------------|----------------|
| Steps 1–2 output | `seurat_obj/`, `splits/` | same — shared, not re-run |
| Metacell path | `metacells/{S}/{M}/` | `metacells/{S}/{M}/k{K}/` |
| Features path | `features_extracted/{S}/{M}/` | `features_extracted/{S}/{M}/k{K}/w{W}kb_hvg{H}/` |
| Models path | `models/.../{S}/{M}/` | `models/.../{S}/{M}/k{K}/w{W}kb_hvg{H}/` |
| Feature storage | single RDS per gene set | same |
| Model outputs | per-gene folder with CSVs | same |
| Config location | `CONFIGS_DIR/SAMPLE_NAME/config.R` (external) | `CONFIGS_DIR/SAMPLE_NAME/config.R` (same file, different parameter values) |
| Git-tracked | no | yes |
