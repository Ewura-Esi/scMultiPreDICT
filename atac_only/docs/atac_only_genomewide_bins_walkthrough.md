# ATAC-only Dense Genome-wide Bin Workflow

This document explains the current ATAC-only dense bin pipeline in this repo, with extra detail for the step-1 script:

- `atac_only/R/02_genome_binning_bins_dense.R`

It is meant to answer three practical questions:

1. What does each step do?
2. What exactly happens inside the genome-binning script?
3. What files are produced and consumed at each stage?

## 1. Pipeline overview

The current ATAC-only dense workflow is the genome-wide fixed-bin workflow, not the old target-window-only dense workflow.

The runner is:

- `atac_only/run_pipeline_bins_dense.R`

It defines 5 steps:

1. `R/02_genome_binning_bins_dense.R`
2. `R/03_metacell_creation_bins_dense.R`
3. `R/04_feature_extraction_bins_dense.R`
4. `R/05_linear_tree_models.R`
5. `R/06_neural_network.R`

Conceptually the workflow is:

1. Tile the genome into fixed 500 bp bins.
2. Count ATAC fragments into those bins.
3. Save that genome-wide bin universe as a reusable bundle.
4. Build metacells from the saved genome-wide ATAC bundle.
5. Smooth genome-wide ATAC once per split.
6. Only then do gene-specific subsetting for `+/- GENE_WINDOW_KB` around each target gene.
7. Train models from those per-gene feature objects.

That means gene-specific logic starts in feature extraction, not in metacell construction.

## 2. Current design choices

These are the key design choices in the current code:

- The bin universe is genome-wide and fixed width, usually 500 bp.
- The default dense label is `bins_500bp_genomewide`.
- Counting can be done for all cells in one pass, then split back into `train`, `validation`, and `test`.
- Counting all cells once is a speed optimization only. It is not used to learn the metacell model.
- Zero-bin filtering defaults to `train` only, not all splits.
- Step 2 learns variable bins and LSI from `train` only.
- Step 2 smooths genome-wide ATAC per split and saves it.
- Step 3 only subsets those saved smoothed bins per gene.
- The shared helpers now rebuild stable canonical bin names from genomic coordinates when needed, so the workflow does not depend on fragile `GRanges` name behavior.
- The shared helpers also use local `Seqinfo` from the saved bin ranges instead of sending Signac out to UCSC just because `GENOME` is `"mm10"` or `"hg38"`.

## 3. Files involved

Main ATAC-only dense files:

- `atac_only/run_pipeline_bins_dense.R`
- `atac_only/R/02_genome_binning_bins_dense.R`
- `atac_only/R/03_metacell_creation_bins_dense.R`
- `atac_only/R/04_feature_extraction_bins_dense.R`
- `atac_only/submit_datasets_bins_dense.sh`
- `atac_only/slurm/run_step_bins_dense.sbatch`
- `atac_only/submit_settings.template.sh`

Shared helper file:

- `shared/R/binning_utils.R`

## 4. Step-by-step workflow

### Step 1: `02_genome_binning_bins_dense.R`

Purpose:

- create a genome-wide fixed-bin ATAC feature space
- count fragments into those bins
- save raw count matrices and metadata for reuse

Inputs:

- a Seurat object that already has `data_split` labels
- an ATAC assay
- either attached fragment objects or `INPUT_FRAGMENTS`
- species/genome information from the config

Outputs:

- `genome_bin_metadata.rds`
- `raw_counts_train.rds`
- `raw_counts_validation.rds`
- `raw_counts_test.rds`

Saved under:

- `OUTPUT_METACELLS_DIR/<label>/genome_bins/`

### Step 2: `03_metacell_creation_bins_dense.R`

Purpose:

- load the saved genome-wide bundle
- choose variable bins from training only
- fit LSI on training only
- build kNN smoothing matrices
- smooth genome-wide ATAC and RNA per split
- save the metacell state

Outputs:

- `train_transforms.rds`
- `smoothed_train.rds`
- `smoothed_validation.rds`
- `smoothed_test.rds`
- `bin_metadata.rds`

Saved under:

- `OUTPUT_METACELLS_DIR/<label>/metacells/`

### Step 3: `04_feature_extraction_bins_dense.R`

Purpose:

- load the saved metacell bundle
- resolve target gene sets
- map genome-wide bins to each target gene window
- subset bins within `+/- GENE_WINDOW_KB`
- min-max scale bins using training cells only
- attach TSS-relative labels like `L1`, `L2`, `R1`, `R2`
- pair ATAC features with RNA targets

Outputs:

- `gene_specific_features.rds`
- `gene_features_metadata.csv`
- `feature_extraction_params.rds`

Saved under:

- `OUTPUT_FEATURES_DIR/<label>/<gene_set>/`

### Step 4: `05_linear_tree_models.R`

Purpose:

- load per-gene feature objects
- train linear and tree-based models

### Step 5: `06_neural_network.R`

Purpose:

- load the same per-gene feature objects
- train the neural network models

## 5. Detailed walkthrough of `02_genome_binning_bins_dense.R`

This section is the detailed walkthrough of the active script.

### 5.1 Script bootstrap

The script:

- loads required R packages
- determines its own directory
- resolves the config path from `SCMULTIPREDICT_CONFIG` or a local fallback
- sources the shared bin helpers
- optionally calls `create_output_directories()`

This makes the script runnable both inside the pipeline runner and on its own.

### 5.2 Dense defaults

If the config does not override them, the script sets:

- `ATAC_BIN_SIZE_BP <- 500L`
- `ATAC_BIN_LABEL <- "bins_500bp_genomewide"`
- `ATAC_BIN_PROCESS_N <- 5000L`
- `ATAC_BIN_COUNT_ALL_CELLS_AT_ONCE <- TRUE`
- `ATAC_BIN_VALIDATE_FRAGMENTS <- TRUE`
- `ATAC_BIN_KEEP_ZERO_BINS <- FALSE`
- `ATAC_BIN_ZERO_FILTER_SCOPE <- "train"`
- `ATAC_BIN_STANDARD_CHROMS_ONLY <- TRUE`

What they mean:

- `ATAC_BIN_SIZE_BP`: tile width
- `ATAC_BIN_PROCESS_N`: chunk size passed into `Signac::FeatureMatrix()`
- `COUNT_ALL_CELLS_AT_ONCE`: scan fragments once, then split columns
- `VALIDATE_FRAGMENTS`: verify fragment/barcode consistency when building the fragment object
- `KEEP_ZERO_BINS`: keep bins with zero counts everywhere
- `ZERO_FILTER_SCOPE`: if zero bins are removed, use `train` only or `all`
- `STANDARD_CHROMS_ONLY`: keep standard chromosomes only

### 5.3 Input discovery

The script looks for the split Seurat object in this order:

1. `INPUT_SEURAT_SPLITS`
2. `ATAC_INPUT_SPLIT_DIR`
3. `OUTPUT_SPLITS_DIR`

It then checks:

- ATAC assay exists
- `data_split` exists in metadata
- each split has at least one cell

### 5.4 Building the genome-wide bin universe

The script calls:

- `get_bsgenome_from_config_fallback()`
- `make_genome_fixed_bins()`

These helpers:

- read chromosome lengths from the configured BSgenome package
- optionally keep only standard chromosomes
- tile each chromosome from position 1 to chromosome end in `bin_size_bp` increments
- assign canonical names like `chr1:1-500`, `chr1:501-1000`

This step defines the feature space once for the entire workflow.

### 5.5 Resolving fragment objects

The script calls:

- `resolve_fragment_objects_for_bins()`

Behavior:

- if `INPUT_FRAGMENTS` is set, create a fragment object from that path
- otherwise reuse fragment objects attached to the Seurat ATAC assay

### 5.6 Counting fragments into bins

The script has two modes.

Current default:

- count all cells at once
- then split columns into `train`, `validation`, and `test`

Alternative:

- count each split separately

Current default is faster because it avoids scanning the fragment file three times.

The actual overlap counting is done by:

- `count_feature_matrix_from_fragments()`

which wraps:

- `Signac::FeatureMatrix()`

The helper then forces stable rownames on the returned sparse matrix.

### 5.7 Zero-bin filtering

After counting, the script optionally removes bins with zero total counts.

Current default behavior:

- remove zero bins
- define zero-ness using `train` only

Why:

- this compresses the bundle before saving
- it avoids letting validation/test decide which bins survive

If `ATAC_BIN_ZERO_FILTER_SCOPE = "all"`, then a bin is kept if any split has counts in it.

### 5.8 Forcing stable bin names before save

Before writing outputs, the script explicitly resets rownames of every split matrix to the canonical retained bin names.

This matters because:

- downstream steps subset matrices by bin name
- matrix/GRanges names can become brittle after serialization if you rely on them implicitly

The current code now makes this explicit.

### 5.9 Metadata bundle

The script saves metadata including:

- feature arm label
- bin size
- genome string
- whether only standard chromosomes were kept
- zero-bin settings
- `process_n`
- whether all cells were counted in one pass
- fragment validation setting
- number of total bins before filtering
- number of retained bins
- split cell counts
- `bin_ranges`
- timestamp

### 5.10 Step-1 outputs

At the end, step 1 writes:

- `raw_counts_train.rds`
- `raw_counts_validation.rds`
- `raw_counts_test.rds`
- `genome_bin_metadata.rds`

These four files are the saved genome-wide count bundle.

## 6. Shared helper functions used by step 1

Important helpers from `shared/R/binning_utils.R`:

- `make_genome_fixed_bins()`
  Creates genome-wide fixed-width bins from BSgenome chromosome sizes.

- `resolve_fragment_objects_for_bins()`
  Builds or retrieves fragment objects.

- `count_feature_matrix_from_fragments()`
  Counts overlaps with `Signac::FeatureMatrix()` and enforces stable rownames.

- `save_genome_bin_count_bundle()`
  Saves count matrices and metadata.

- `load_genome_bin_count_bundle()`
  Reloads the bundle and now reattaches stable feature names.

- `get_feature_range_names_safe()`
  Rebuilds canonical names from genomic coordinates if needed.

## 7. Detailed walkthrough of step 2

Step 2 starts from the saved bundle, not from fragments.

Main operations:

1. load the saved genome-bin bundle
2. load the split Seurat object
3. align cells in the count matrices to the split cell order
4. select variable bins from `train` only
5. fit LSI on `train` only
6. project `validation` and `test` into the training LSI space
7. build `A_smooth` for each split
8. smooth genome-wide ATAC for each split
9. smooth RNA for each split
10. save the metacell bundle

Important helper functions:

- `select_variable_bins_from_counts()`
- `build_bin_lsi_fit()`
- `project_bin_lsi_from_counts()`
- `build_knn_smooth()`
- `smooth_atac_features()`
- `smooth_rna_features()`

Important current implementation detail:

- the shared helper now uses local `Seqinfo` from the saved bin ranges when constructing the Signac chromatin assay
- it does not need to resolve `GENOME = "mm10"` through UCSC

## 8. Detailed walkthrough of step 3

Step 3 is where the workflow becomes gene-specific.

It:

1. loads the metacell bundle
2. checks that genome-wide smoothed ATAC exists
3. loads gene annotation from the ATAC assay or EnsDb fallback
4. harmonizes the annotation to the feature ranges
5. resolves the requested target gene sets
6. maps bins to each target gene window
7. extracts those bins from the saved smoothed ATAC matrices
8. min-max scales each bin using train only
9. relabels bins by TSS-relative position
10. pairs the ATAC matrices with smoothed RNA targets
11. writes one per-gene feature object list

This is where `+/- GENE_WINDOW_KB` is applied.

It is not applied in step 1 or step 2.

## 9. Submission flow

Submission entry point:

- `atac_only/submit_datasets_bins_dense.sh`

This script:

- discovers dataset configs
- maps resource settings to dense steps
- submits step jobs with dependencies

Dense step mapping:

1. `genome_bins`
2. `metacell`
3. `feature_extract`
4. `linear_models`
5. `neural_network`

Each SLURM job runs:

- `atac_only/slurm/run_step_bins_dense.sbatch`

That step runner:

- activates the configured conda environment
- exports `SCMULTIPREDICT_CONFIG`
- calls `Rscript run_pipeline_bins_dense.R --steps N`

## 10. Cluster settings

Template:

- `atac_only/submit_settings.template.sh`

Important settings:

- `PARTITION`
- `CONDA_ENV_R`
- `CONFIGS_DIR`
- `LOG_BASE_DIR`

Standard step resources:

- `STEP_1_*` through `STEP_4_*`

Dense-specific optional overrides:

- `DENSE_STEP_1_*`
- `DENSE_STEP_2_*`
- `DENSE_STEP_3_*`
- `DENSE_STEP_4_*`
- `DENSE_STEP_5_*`

Dense fallback mapping:

- dense step 1 falls back to `STEP_1`
- dense step 2 falls back to `STEP_1`
- dense step 3 falls back to `STEP_2`
- dense step 4 falls back to `STEP_3`
- dense step 5 falls back to `STEP_4`

## 11. Important files written by each step

### Step 1

- `genome_bins/raw_counts_train.rds`
- `genome_bins/raw_counts_validation.rds`
- `genome_bins/raw_counts_test.rds`
- `genome_bins/genome_bin_metadata.rds`

### Step 2

- `metacells/train_transforms.rds`
- `metacells/smoothed_train.rds`
- `metacells/smoothed_validation.rds`
- `metacells/smoothed_test.rds`
- `metacells/bin_metadata.rds`

### Step 3

Per gene set:

- `features/<label>/<gene_set>/gene_specific_features.rds`
- `features/<label>/<gene_set>/gene_features_metadata.csv`
- `features/<label>/<gene_set>/feature_extraction_params.rds`

## 12. Common questions

### Why count all cells once?

Because it is faster than scanning the fragment file three times.

This is only a counting optimization.

The actual learning step still uses `train` only for:

- variable-bin selection
- LSI fitting
- train-based scaling

### Why is zero filtering in step 1 at all?

Because step 1 is also the bundle-compression step.

Step 2 still does model-related selection, but step 1 prevents carrying a huge matrix full of guaranteed-dead bins into all downstream steps.

### Why is the current zero filter scope `train`?

To avoid using held-out splits to decide which bins exist in the retained feature universe.

### Why is ATAC smoothing not gene-specific anymore?

Because the current design smooths genome-wide ATAC once in step 2 and only subsets per gene in step 3.

That keeps metacell construction and ATAC normalization global until feature extraction.

## 13. Recommended mental model

If you want one short mental model for the whole workflow, use this:

- step 1 builds and saves the genome-wide ATAC representation
- step 2 turns that representation into a metacell-aware smoothed representation
- step 3 carves out gene-local windows from that smoothed genome-wide representation
- steps 4 and 5 train models on the per-gene objects

That is the current intended behavior of the ATAC-only dense genome-wide bin pipeline.
