# ATAC-only Genome-wide Bin Function Guide for Beginners

This guide explains the functions used in the current ATAC-only dense genome-wide bin workflow.

It is written for someone who is new to the codebase and wants to answer questions like:

- "What does this function actually do?"
- "When is this function used?"
- "Should I think of this as a biology function, a matrix function, or a pipeline helper?"

This guide focuses on the functions in these files:

- `atac_only/run_pipeline_bins_dense.R`
- `atac_only/R/02_genome_binning_bins_dense.R`
- `atac_only/R/03_metacell_creation_bins_dense.R`
- `atac_only/R/04_feature_extraction_bins_dense.R`
- `shared/R/binning_utils.R`

## 1. First, the big picture

The workflow has 5 steps:

1. build genome-wide 500 bp bins and count fragments
2. build metacells from those saved bins
3. extract gene-specific windows from the saved smoothed genome-wide bins
4. train linear and tree-based models
5. train neural network models

The code is split into:

- small script-local helper functions
- many reusable shared helper functions in `shared/R/binning_utils.R`

The shared helpers do most of the real work.

## 2. How to read this guide

For each function, I use four beginner-friendly labels:

- **What it does**: plain-English summary
- **What goes in**: important inputs
- **What comes out**: important outputs
- **Where it is used**: which step uses it

## 3. Script-local helper functions

These are small helpers defined directly inside the step scripts.

### `get_script_dir()`

Files:

- `atac_only/R/02_genome_binning_bins_dense.R`
- `atac_only/R/03_metacell_creation_bins_dense.R`
- `atac_only/R/04_feature_extraction_bins_dense.R`

**What it does**

Finds the folder that the current script lives in.

**Why this exists**

So the script can reliably find nearby files like:

- `config_template.R`
- `shared/R/binning_utils.R`

even if you run the script from a different working directory.

**What goes in**

- nothing directly

**What comes out**

- a directory path

**Where it is used**

- at the top of steps 1, 2, and 3

### `create_bin_overlay_config(base_config_path)`

File:

- `atac_only/run_pipeline_bins_dense.R`

**What it does**

Builds a temporary config file on top of your base dataset config.

**Why this exists**

The dense workflow wants to:

- keep the same dataset settings
- but write outputs to dense-specific folders
- and add dense-specific defaults like `bins_500bp_genomewide`

Instead of editing your real config, the runner creates a temporary overlay config.

**What goes in**

- path to your real `config.R`

**What comes out**

- path to a temporary config file

**Where it is used**

- by the pipeline runner before step execution starts

### `print_config()`

File:

- `atac_only/run_pipeline_bins_dense.R`

**What it does**

Prints a short config summary if the config provides such a function.

**Why this exists**

It gives you a quick check of:

- sample name
- genome
- output folders
- key settings

If the config does not define it, the runner creates a fallback version that only prints a simple info message.

### ``%||%``

File:

- `atac_only/R/04_feature_extraction_bins_dense.R`

**What it does**

Returns the left value if it is not `NULL`; otherwise returns the right value.

**Beginner way to think about it**

It means:

- "use this value if it exists, otherwise use this backup value"

**Example**

If metadata already stores the ATAC normalization label, use it.
If not, fall back to `"smooth_cpm_log1p_genomewide_saved"`.

## 4. Path and config helper functions

These functions mainly help the pipeline find files and packages.

### `normalize_optional_path_bin(path_value)`

**What it does**

Cleans up an optional path string.

**What it fixes**

- `NULL`
- empty strings
- paths with `~`

**What comes out**

- a usable path string or `""`

### `resolve_target_gene_file_bin(resolved_var, user_var, auto_var, use_gene_set)`

**What it does**

Chooses which gene file path to use.

**Beginner way to think about it**

It decides between:

- a path that is already resolved
- a path the user typed directly
- an automatically generated default path

### `resolve_target_gene_sets_bin(...)`

**What it does**

Loads the actual gene names for the requested gene sets.

**What goes in**

- `MODEL_GENE_SET`
- resolved HVG gene file path
- resolved random gene file path

**What comes out**

- a list like:
  - `HVG -> vector of genes`
  - `Random_genes -> vector of genes`

**Where it is used**

- step 2
- step 3

### `get_ensdb_from_config_fallback()`

**What it does**

Gets the annotation database object from the config.

**Beginner way to think about it**

This is the function that says:

- "what gene annotation package should I use for this species?"

### `get_bsgenome_from_config_fallback()`

**What it does**

Gets the BSgenome object from the config.

**Beginner way to think about it**

This is the function that says:

- "what genome sequence and chromosome lengths should I use?"

It is critical for genome-wide binning.

## 5. Matrix safety helper functions

These functions protect the workflow from annoying matrix naming problems.

### `ensure_dgCMatrix(matrix_like)`

**What it does**

Converts a matrix-like object into a sparse `dgCMatrix` if it is not already one.

**Why this matters**

ATAC matrices are huge.

Sparse matrices are much more memory-efficient because most entries are zero.

### `get_matrix_dimnames_safe(matrix_like)`

**What it does**

Safely reads matrix rownames and colnames from `dimnames()`.

**Why this exists**

Some matrix classes behave oddly with plain `rownames()` and `colnames()`.

### `get_matrix_rownames_safe(matrix_like)`

**What it does**

Safely returns matrix rownames.

### `get_matrix_colnames_safe(matrix_like)`

**What it does**

Safely returns matrix colnames.

### `set_matrix_rownames_safe(matrix_like, feature_names)`

**What it does**

Safely sets matrix rownames.

**Why this matters**

The workflow subsets bins by name later.
If rownames are missing or unstable, downstream steps fail.

### `set_matrix_colnames_safe(matrix_like, cell_names)`

**What it does**

Safely sets matrix colnames.

### `ensure_count_matrix_feature_names(counts_matrix, feature_names, context_label)`

**What it does**

Makes sure a count matrix has the expected feature names.

**Beginner way to think about it**

This is a guard rail.

It checks:

- does the matrix have the right number of rows?
- are the rownames missing or broken?

If needed, it repairs them using the canonical feature names.

### `ensure_sparse_assay_counts(obj, assay)`

**What it does**

Makes sure the selected Seurat assay stores its counts in sparse format.

**Where it is used**

- mainly in combined workflows and RNA handling

## 6. RNA PCA helper functions

These are more important for the combined workflow than ATAC-only, but they are still part of the shared helper file.

### `build_rna_pca_fit(obj, pca_dims, nfeatures = 3000L)`

**What it does**

Builds an RNA PCA model from training data.

**What goes in**

- a Seurat object
- number of PCA dimensions
- how many variable genes to use

**What comes out**

- variable features
- gene means and standard deviations
- PCA rotation
- training PCA scores

### `project_rna_pca(obj, fit)`

**What it does**

Projects new cells into a PCA model learned earlier.

**Beginner way to think about it**

If `build_rna_pca_fit()` learns the PCA space on training cells, this function places validation/test cells into that same space.

## 7. Genomic range helper functions

These functions deal with genes, windows, chromosomes, and bins.

### `harmonize_annotation_to_features(gene_annotation, feature_ranges)`

**What it does**

Makes gene annotation and feature ranges compatible.

**What it fixes**

- chromosome naming style
- standard chromosome filtering
- matching seqlevels

**Why this matters**

If the annotation says `1` and the bins say `chr1`, overlap code can fail.

### `collapse_gene_annotation(gene_annotation)`

**What it does**

Keeps one annotation row per gene name.

**Beginner way to think about it**

Genes can appear more than once in annotation objects.
This function reduces that duplication.

### `make_feature_names_from_granges(gr)`

**What it does**

Turns genomic ranges into names like:

- `chr1:1-500`
- `chr1:501-1000`

This is the canonical naming scheme for bins in this workflow.

### `get_feature_range_names_safe(feature_ranges)`

**What it does**

Safely gets feature names from genomic ranges.

**Why this matters**

If `GRanges` names are missing or unstable after save/load, this function rebuilds them from coordinates.

This is one of the important recent fixes.

### `make_tss_windows(gene_annotation_set, window_bp)`

**What it does**

Builds a symmetric window around each gene TSS.

**Example**

If `window_bp = 250000`, the function creates:

- `TSS - 250 kb`
- `TSS + 250 kb`

### `make_global_fixed_bins(seed_ranges, bin_size_bp = 500L)`

**What it does**

Tiles input regions into fixed-width bins.

**Important**

This one does not tile the whole genome by itself.
It tiles whatever ranges you give it.

### `make_genome_fixed_bins(bsgenome, bin_size_bp = 500L, standard_only = TRUE)`

**What it does**

Builds the genome-wide 500 bp bin universe.

**This is one of the most important functions in step 1.**

It:

- reads chromosome lengths from BSgenome
- loops through chromosomes
- creates fixed bins from start to end

### `make_dense_target_gene_bins(...)`

**What it does**

Builds bins only inside target-gene windows.

**Important note**

This helper reflects the older dense-window idea.
It is not the main strategy of the current ATAC-only genome-wide dense workflow.

The current dense workflow uses genome-wide bins first.

## 8. Fragment counting helper functions

These functions connect the genome bins to the fragment file.

### `resolve_fragment_objects_for_bins(seurat_obj, fragment_path = "", validate_fragments = TRUE)`

**What it does**

Chooses how to get fragment objects.

Two cases:

- use `INPUT_FRAGMENTS` from the config
- or reuse fragment objects already attached to the Seurat ATAC assay

### `count_feature_matrix_from_fragments(fragment_objects, feature_ranges, cells, process_n = 2000L, verbose = TRUE)`

**What it does**

Counts how many fragments from each cell overlap each feature.

**This is the main counting function used in step 1.**

Inside, it calls:

- `Signac::FeatureMatrix()`

Then it:

- converts the result to sparse format
- enforces stable feature rownames

**What comes out**

- sparse matrix: features x cells

## 9. Bundle save/load helper functions

These functions save and reload the genome-wide count bundle.

### `save_genome_bin_count_bundle(output_dir, counts_by_split, metadata)`

**What it does**

Writes the step-1 outputs to disk.

It saves:

- `raw_counts_train.rds`
- `raw_counts_validation.rds`
- `raw_counts_test.rds`
- `genome_bin_metadata.rds`

### `load_genome_bin_count_bundle(input_dir)`

**What it does**

Reads the saved genome-bin bundle back into R.

**Important recent behavior**

It now reattaches canonical feature names to every split matrix.

That prevents bugs in downstream alignment.

## 10. Chromatin-assay alignment helper functions

These functions help the Signac/LSI steps stay aligned.

### `resolve_chromatin_assay_genome(feature_ranges, genome = NULL)`

**What it does**

Chooses the genome information to hand to `CreateChromatinAssay()`.

**Important recent behavior**

It prefers local `Seqinfo` from the saved bin ranges.

That means the code does not need to go out to UCSC just because the config says:

- `GENOME = "mm10"`

### `align_feature_ranges_to_counts(counts_matrix, feature_ranges, context_label = "training bin counts")`

**What it does**

Makes sure a matrix and a `GRanges` object are talking about the same features in the same order.

**Why this matters**

If row 10 in the matrix is not the same bin as row 10 in the genomic ranges, everything downstream becomes wrong.

### `map_feature_ids_to_canonical(feature_ids, assay_feature_names, canonical_feature_names, context_label = "features")`

**What it does**

Maps feature names from one naming scheme to the canonical naming scheme used by the workflow.

**Beginner way to think about it**

This is a translator between:

- names inside a Seurat/Signac object
- names used by the saved genome-bin bundle

## 11. Variable-bin and LSI helper functions

These functions are central to step 2.

### `select_variable_bins_from_counts(counts_train, feature_ranges, genome = NULL, min_cutoff = "q5")`

**What it does**

Selects high-signal bins from the training count matrix.

**Why this exists**

The genome-wide bundle may contain millions of bins.
Not all of them are useful for building the metacell space.

This function uses training cells only to decide which bins are variable enough to keep for LSI.

### `build_bin_lsi_fit(counts_train, feature_ranges, ncomp = 30L, min_cutoff = "q0", genome = NULL)`

**What it does**

Builds the training LSI model from the selected bins.

It:

1. makes a chromatin assay
2. computes top features
3. runs TF-IDF
4. runs SVD
5. drops the first component
6. stores loadings and IDF for future projection

**What comes out**

- feature loadings
- training LSI scores
- IDF vector
- selected training bin names and ranges

### `project_bin_lsi_from_counts(counts_split, train_fit)`

**What it does**

Projects validation/test bins into the LSI space learned from training cells.

**Beginner way to think about it**

This is the ATAC equivalent of:

- "use the training coordinate system"
- "place new cells into that same system"

## 12. Standardization and smoothing helper functions

These functions turn latent coordinates into metacell neighborhoods and smoothed matrices.

### `z_fit_cols(M)`

**What it does**

Learns the mean and standard deviation of each column.

**Where it is used**

- to z-score LSI or PCA coordinates

### `z_apply_cols(M, mu, sd)`

**What it does**

Applies z-scoring using previously learned means and standard deviations.

### `build_knn_smooth(scores, cell_names, k_smooth = 20L, seed = 1L)`

**What it does**

Builds the cell-cell smoothing matrix.

**Beginner way to think about it**

This function finds each cell’s nearest neighbors and creates a weighted averaging matrix.

Later, multiplying counts by this matrix produces smoothed metacell-like values.

### `smooth_atac_features(feature_counts, A_smooth)`

**What it does**

Smooths ATAC counts using the kNN matrix and then normalizes them.

It performs:

1. raw counts
2. kNN smoothing
3. CPM normalization
4. log1p transform

**What comes out**

- smoothed log1p ATAC matrix
- smoothed library size
- smoothed counts

### `smooth_rna_features(rna_counts, A_smooth)`

**What it does**

Does the same smoothing and normalization pipeline for RNA.

It returns:

- smoothed log1p RNA matrix
- smoothed RNA library size

## 13. Gene-mapping and feature-extraction helper functions

These functions are central to step 3.

### `build_gene_to_feature_names(feature_ranges, gene_annotation, target_genes, gene_window_kb)`

**What it does**

Maps bins to target genes.

**How it works**

1. keep only the requested genes
2. make TSS-centered windows
3. find bins whose centers fall inside each gene window

**What comes out**

- cleaned gene annotation
- gene windows
- list mapping each gene to its bin names

### `extract_feature_matrix_by_name(feature_names, split_bundle)`

**What it does**

Pulls out selected ATAC bins from a saved split bundle.

**What comes out**

- matrix of cells x bins

### `extract_gene_expression_from_split(gene_name, split_bundle)`

**What it does**

Pulls the RNA target values for one gene from one split bundle.

**What comes out**

- numeric vector of target expression values

### `load_bin_metacell_bundle(input_dir)`

**What it does**

Loads the saved step-2 outputs for:

- train
- validation
- test
- metadata

### `fit_minmax_from_train(train_mat, val_mat, test_mat)`

**What it does**

Fits per-bin min-max scaling using only training cells.

Then it applies that same scaling to validation and test.

**Why this matters**

This avoids leakage from held-out data.

**What comes out**

- scaled train matrix
- scaled validation matrix
- scaled test matrix
- stored min values
- stored max values

### `scale_fn(mat)`

**What it does**

This is a small inner helper defined inside `fit_minmax_from_train()`.

It applies the already learned min-max rule to a matrix.

You do not call it directly from outside.

### `assign_tss_relative_labels(bin_names, gene_name, gene_annotation, feature_ranges, bin_size_bp = 500L)`

**What it does**

Renames bins by position relative to the gene’s TSS.

**Example**

- `L1` = first upstream bin
- `L2` = second upstream bin
- `R1` = first downstream bin

**Why this is helpful**

The models then see a gene-centered feature layout instead of raw genomic coordinates.

## 14. What each step mainly calls

This section gives you a simple "who calls what" summary.

### Step 1 mostly uses

- `get_script_dir()`
- `get_bsgenome_from_config_fallback()`
- `make_genome_fixed_bins()`
- `resolve_fragment_objects_for_bins()`
- `count_feature_matrix_from_fragments()`
- `get_feature_range_names_safe()`
- `set_matrix_rownames_safe()`
- `save_genome_bin_count_bundle()`

### Step 2 mostly uses

- `get_script_dir()`
- `load_genome_bin_count_bundle()`
- `select_variable_bins_from_counts()`
- `build_bin_lsi_fit()`
- `project_bin_lsi_from_counts()`
- `z_fit_cols()`
- `z_apply_cols()`
- `build_knn_smooth()`
- `smooth_atac_features()`
- `smooth_rna_features()`

### Step 3 mostly uses

- `get_script_dir()`
- `load_bin_metacell_bundle()`
- `resolve_target_gene_file_bin()`
- `resolve_target_gene_sets_bin()`
- `get_ensdb_from_config_fallback()`
- `harmonize_annotation_to_features()`
- `build_gene_to_feature_names()`
- `extract_feature_matrix_by_name()`
- `fit_minmax_from_train()`
- `assign_tss_relative_labels()`
- `extract_gene_expression_from_split()`
- ``%||%``

## 15. Which functions matter most to understand first

If you are a beginner, start with these first:

1. `make_genome_fixed_bins()`
2. `count_feature_matrix_from_fragments()`
3. `save_genome_bin_count_bundle()`
4. `load_genome_bin_count_bundle()`
5. `select_variable_bins_from_counts()`
6. `build_bin_lsi_fit()`
7. `build_knn_smooth()`
8. `smooth_atac_features()`
9. `build_gene_to_feature_names()`
10. `extract_feature_matrix_by_name()`
11. `fit_minmax_from_train()`
12. `assign_tss_relative_labels()`

If you understand those 12, you understand most of the workflow.

## 16. Simple mental model for the functions

You can think of the functions in 5 groups:

- **setup functions**
  They find configs, directories, and packages.

- **bin-building functions**
  They define what the ATAC feature space is.

- **counting functions**
  They turn fragments into matrices.

- **metacell functions**
  They learn the latent space and smooth the data.

- **feature-extraction functions**
  They turn the genome-wide smoothed matrices into gene-specific model inputs.

That is the easiest beginner-friendly way to organize the code in your head.
