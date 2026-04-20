# ============================================================================
# Step_030b: Combined metacell creation using RNA PCA + ATAC bins
# ============================================================================
# Purpose: keep the RNA branch of the combined pipeline unchanged while
# replacing peak-based ATAC smoothing with a bin-native ATAC representation.
#
# APPROACH
# - Build a broad set of fixed-width genomic bins (default 500 bp) across the
#   merged ATAC peak universe so metacells are not target-gene dependent.
# - Count fragments into those bins for each split.
# - Select variable bins from TRAINING cells only.
# - Fit RNA PCA and bin-based ATAC LSI on TRAIN only.
# - Build a joint TRAIN space from z-scored RNA PCA and ATAC bin LSI.
# - Project validation/test into the training spaces and smooth within split.
# - Reserve TSS-window bin selection for combined Step 04 feature extraction.
#
# NORMALIZATION
# - RNA predictors/targets:  raw counts -> kNN smooth -> CPM -> log1p
# - ATAC predictors:         raw counts -> kNN smooth -> CPM -> log1p
# - TF-IDF is used ONLY inside build_bin_lsi_fit() for the ATAC LSI embedding.
#
# OUTPUTS (saved to ATAC_BIN_METACELL_OUTPUT_DIR)
# - train_transforms.rds
# - smoothed_train.rds / smoothed_validation.rds / smoothed_test.rds
# - bin_metadata.rds
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Signac)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(Matrix)
  library(RANN)
})

if (!requireNamespace("irlba", quietly = TRUE)) {
  stop("Package 'irlba' is required. Install it before running the combined bin metacell script.")
}

# ----------------------------------------------------------------------------
# Load configuration
# ----------------------------------------------------------------------------
get_script_dir <- function() {
  sourced_files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
  if (length(sourced_files) > 0) {
    return(dirname(normalizePath(sourced_files[[length(sourced_files)]], mustWork = FALSE)))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)))
  }
  "."
}
script_dir <- get_script_dir()

env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
if (nchar(env_config) > 0) {
  config_path <- normalizePath(env_config, mustWork = FALSE)
} else {
  config_path <- file.path(script_dir, "config_template.R")
  if (!file.exists(config_path)) {
    config_path <- "config_template.R"
  }
}

if (!file.exists(config_path)) {
  stop("Configuration file not found: ", config_path,
       "\n  Tip: set SCMULTIPREDICT_CONFIG=/path/to/your/config.R")
}

cat("Loading configuration from:", config_path, "\n")
source(config_path)

if (exists("load_annotation_packages", inherits = TRUE) &&
    is.function(get("load_annotation_packages", inherits = TRUE))) {
  load_annotation_packages()
}

source(file.path(script_dir, "..", "..", "shared", "R", "binning_utils.R"))

if (exists("create_output_directories", inherits = TRUE) &&
    is.function(get("create_output_directories", inherits = TRUE))) {
  create_output_directories()
}

# ----------------------------------------------------------------------------
# Resolve parameters and output locations
# ----------------------------------------------------------------------------
if (!exists("ATAC_BIN_SIZE_BP")) ATAC_BIN_SIZE_BP <- 500L
if (!exists("ATAC_BIN_LABEL")) {
  ATAC_BIN_LABEL <- sprintf("bins_%dbp_tss", as.integer(ATAC_BIN_SIZE_BP))
}
if (!exists("ATAC_BIN_GENE_WINDOW_KB")) {
  ATAC_BIN_GENE_WINDOW_KB <- if (exists("GENE_WINDOW_KB")) GENE_WINDOW_KB else 250L
}
if (!exists("ATAC_BIN_TILE_MODE")) {
  ATAC_BIN_TILE_MODE <- "sparse"
}
if (!exists("ATAC_BIN_MIN_CUTOFF")) {
  ATAC_BIN_MIN_CUTOFF <- if (exists("ATAC_MIN_PEAK_QUANTILE")) ATAC_MIN_PEAK_QUANTILE else "q5"
}
if (!exists("ATAC_BIN_PROCESS_N")) ATAC_BIN_PROCESS_N <- 2000L
if (!exists("ATAC_BIN_LSI_DIMS")) {
  ATAC_BIN_LSI_DIMS <- if (exists("ATAC_LSI_DIMS")) ATAC_LSI_DIMS
                       else if (exists("LSI_DIMS"))  LSI_DIMS
                       else if (exists("PCA_DIMS"))  PCA_DIMS
                       else                          30L
}
if (!exists("ATAC_BIN_K_NEIGHBORS")) {
  ATAC_BIN_K_NEIGHBORS <- if (exists("ATAC_K_NEIGHBORS")) ATAC_K_NEIGHBORS
                          else if (exists("K_NEIGHBORS"))  K_NEIGHBORS
                          else                             20L
}
if (!exists("ATAC_BIN_RANDOM_SEED")) {
  ATAC_BIN_RANDOM_SEED <- if (exists("ATAC_RANDOM_SEED")) ATAC_RANDOM_SEED
                          else if (exists("SEED_METACELL")) SEED_METACELL
                          else                              123L
}

base_metacell_dir <- if (exists("OUTPUT_METACELLS_DIR")) {
  OUTPUT_METACELLS_DIR
} else {
  file.path(".", "metacells")
}

if (!exists("ATAC_BIN_METACELL_OUTPUT_DIR")) {
  ATAC_BIN_METACELL_OUTPUT_DIR <- file.path(base_metacell_dir, ATAC_BIN_LABEL)
}
ATAC_BIN_METACELL_OUTPUT_DIR <- path.expand(ATAC_BIN_METACELL_OUTPUT_DIR)
dir.create(ATAC_BIN_METACELL_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (exists("INPUT_SEURAT_SPLITS") &&
    nzchar(INPUT_SEURAT_SPLITS) &&
    file.exists(path.expand(INPUT_SEURAT_SPLITS))) {
  input_file <- path.expand(INPUT_SEURAT_SPLITS)
} else if (exists("OUTPUT_SPLITS_DIR")) {
  input_file <- file.path(path.expand(OUTPUT_SPLITS_DIR),
                          paste0(SAMPLE_NAME, "_seurat_obj_with_splits.rds"))
} else {
  stop("Combined bin metacell creation requires INPUT_SEURAT_SPLITS or OUTPUT_SPLITS_DIR.")
}
if (!file.exists(input_file)) {
  stop(sprintf("Combined split Seurat object not found: %s", input_file))
}

model_gene_set <- if (exists("MODEL_GENE_SET")) MODEL_GENE_SET else "both"
use_hvg_targets <- model_gene_set %in% c("HVG", "both")
use_random_targets <- model_gene_set %in% c("Random_genes", "both")

resolved_hvg_gene_file <- resolve_target_gene_file_bin(
  "RESOLVED_HVG_GENE_FILE", "HVG_GENE_FILE", "AUTO_HVG_GENE_FILE", use_hvg_targets
)
resolved_random_gene_file <- resolve_target_gene_file_bin(
  "RESOLVED_RANDOM_GENE_FILE", "RANDOM_GENE_FILE", "AUTO_RANDOM_GENE_FILE", use_random_targets
)

gene_sets <- resolve_target_gene_sets_bin(
  model_gene_set = model_gene_set,
  resolved_hvg_gene_file = resolved_hvg_gene_file,
  resolved_random_gene_file = resolved_random_gene_file,
  context_label = "combined bin metacell creation"
)
target_genes <- unique(unlist(gene_sets, use.names = FALSE))

pca_dims <- if (exists("PCA_DIMS")) as.integer(PCA_DIMS) else 30L
lsi_dims <- as.integer(ATAC_BIN_LSI_DIMS)
k_neighbors <- as.integer(ATAC_BIN_K_NEIGHBORS)
n_variable_features <- if (exists("N_VARIABLE_FEATURES")) as.integer(N_VARIABLE_FEATURES) else 3000L
bin_size_bp <- as.integer(ATAC_BIN_SIZE_BP)
gene_window_kb <- as.integer(ATAC_BIN_GENE_WINDOW_KB)
atac_bin_tile_mode <- tolower(trimws(as.character(ATAC_BIN_TILE_MODE[[1]])))
if (!atac_bin_tile_mode %in% c("sparse", "dense")) {
  stop(sprintf("ATAC_BIN_TILE_MODE must be 'sparse' or 'dense', not '%s'.", atac_bin_tile_mode))
}
seed <- as.integer(ATAC_BIN_RANDOM_SEED)
set.seed(seed)

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 030b: Metacell Creation (Combined bins, PCA+LSI)\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Input Seurat splits:  %s\n", input_file))
cat(sprintf("Output dir:           %s\n", ATAC_BIN_METACELL_OUTPUT_DIR))
cat(sprintf("ATAC feature arm:     %s\n", ATAC_BIN_LABEL))
cat(sprintf("Bin size:             %d bp\n", bin_size_bp))
cat(sprintf("TSS window:           +/- %d kb (symmetric around TSS)\n", gene_window_kb))
cat(sprintf("Tile mode:            %s\n", atac_bin_tile_mode))
cat(sprintf("Variable-bin cutoff:  %s\n", ATAC_BIN_MIN_CUTOFF))
cat(sprintf("RNA PCA dims:         %d\n", pca_dims))
cat(sprintf("ATAC bin LSI dims:    %d\n", lsi_dims))
cat(sprintf("k neighbors:          %d\n", k_neighbors))
cat(sprintf("RNA normalisation:    raw counts -> kNN smooth -> CPM -> log1p\n"))
cat(sprintf("ATAC normalisation:   raw counts -> kNN smooth -> CPM -> log1p\n"))
cat(sprintf("Joint space:          z-scored RNA PCA + z-scored ATAC bin LSI\n"))
cat(sprintf("Target gene sets:     %s\n\n", paste(names(gene_sets), collapse = ", ")))

# ----------------------------------------------------------------------------
# Load and validate the split Seurat object
# ----------------------------------------------------------------------------
seurat_obj <- readRDS(input_file)

if (!"RNA" %in% names(seurat_obj@assays)) {
  stop("RNA assay not found in the split Seurat object.")
}
if (!"ATAC" %in% names(seurat_obj@assays)) {
  stop("ATAC assay not found in the split Seurat object.")
}
if (!"data_split" %in% colnames(seurat_obj@meta.data)) {
  stop("data_split column not found in the Seurat object metadata.")
}

for (split_name in c("train", "validation", "test")) {
  n_cells <- sum(seurat_obj$data_split == split_name)
  cat(sprintf("  %s cells: %d\n", split_name, n_cells))
  if (n_cells == 0) {
    stop(sprintf("No cells found for split: %s", split_name))
  }
}

# ----------------------------------------------------------------------------
# Build the bin universe for combined metacell construction
# ----------------------------------------------------------------------------
DefaultAssay(seurat_obj) <- "ATAC"
peak_ranges <- granges(seurat_obj[["ATAC"]])
if (is.null(names(peak_ranges)) || anyNA(names(peak_ranges))) {
  names(peak_ranges) <- rownames(seurat_obj[["ATAC"]])
}
peak_ranges <- GenomeInfoDb::keepStandardChromosomes(peak_ranges, pruning.mode = "coarse")

bin_universe_label <- "broad_peak_universe"
bin_seed_count <- 0L
bin_ranges_all <- GenomicRanges::GRanges()

if (identical(atac_bin_tile_mode, "dense")) {
  gene_annotation <- tryCatch(
    Annotation(seurat_obj[["ATAC"]]),
    error = function(e) NULL
  )

  if (!is.null(gene_annotation) && length(gene_annotation) > 0) {
    cat(sprintf("\nUsing annotation attached to ATAC assay: %d entries\n", length(gene_annotation)))
  } else {
    ensdb <- get_ensdb_from_config_fallback()
    gene_annotation <- GetGRangesFromEnsDb(ensdb = ensdb)

    if (SPECIES == "mouse") {
      seqlevels(gene_annotation) <- paste0("chr", seqlevels(gene_annotation))
    } else {
      seqlevelsStyle(gene_annotation) <- "UCSC"
    }

    cat(sprintf("\nUsing EnsDb fallback annotation: %d entries\n", length(gene_annotation)))
  }

  harmonized <- harmonize_annotation_to_features(gene_annotation, peak_ranges)
  gene_annotation <- harmonized$gene_annotation
  peak_ranges <- harmonized$feature_ranges

  dense_bin_info <- make_dense_target_gene_bins(
    gene_annotation = gene_annotation,
    target_genes = target_genes,
    gene_window_kb = gene_window_kb,
    bin_size_bp = bin_size_bp
  )
  bin_ranges_all <- dense_bin_info$bin_ranges
  bin_seed_count <- length(dense_bin_info$gene_windows)
  bin_universe_label <- "dense_target_gene_windows"

  if (length(bin_ranges_all) == 0) {
    stop("No dense ATAC bins were created from the target-gene TSS windows.")
  }

  cat(sprintf(
    "\nCreated %d unique %d bp bins across %d target-gene TSS windows\n",
    length(bin_ranges_all), bin_size_bp, bin_seed_count
  ))
} else {
  peak_seed_ranges <- GenomicRanges::reduce(peak_ranges, ignore.strand = TRUE)
  bin_ranges_all <- make_global_fixed_bins(peak_seed_ranges, bin_size_bp = bin_size_bp)
  bin_seed_count <- length(peak_seed_ranges)

  if (length(bin_ranges_all) == 0) {
    stop("No ATAC bins were created from the broad ATAC peak universe.")
  }

  cat(sprintf(
    "\nCreated %d unique %d bp bins across %d merged ATAC intervals\n",
    length(bin_ranges_all), bin_size_bp, bin_seed_count
  ))
}

fragment_path <- if (exists("INPUT_FRAGMENTS")) INPUT_FRAGMENTS else ""
fragment_objects <- resolve_fragment_objects_for_bins(
  seurat_obj = seurat_obj,
  fragment_path = fragment_path,
  validate_fragments = TRUE
)

split_cells <- list(
  train = colnames(seurat_obj)[seurat_obj$data_split == "train"],
  validation = colnames(seurat_obj)[seurat_obj$data_split == "validation"],
  test = colnames(seurat_obj)[seurat_obj$data_split == "test"]
)

# ----------------------------------------------------------------------------
# Count bins for each split and keep only TRAIN-selected variable bins
# ----------------------------------------------------------------------------
raw_counts_by_split_all <- lapply(names(split_cells), function(split_name) {
  cells <- split_cells[[split_name]]
  cat(sprintf("\nCounting bins from fragments for %s (%d cells)...\n", split_name, length(cells)))
  counts <- count_feature_matrix_from_fragments(
    fragment_objects = fragment_objects,
    feature_ranges = bin_ranges_all,
    cells = cells,
    process_n = ATAC_BIN_PROCESS_N,
    verbose = TRUE
  )
  counts[, cells, drop = FALSE]
})
names(raw_counts_by_split_all) <- names(split_cells)

cat("\nSelecting variable bins from training only...\n")
variable_bin_names <- select_variable_bins_from_counts(
  counts_train = raw_counts_by_split_all$train,
  feature_ranges = bin_ranges_all,
  genome = if (exists("GENOME")) GENOME else NULL,
  min_cutoff = ATAC_BIN_MIN_CUTOFF
)
if (length(variable_bin_names) == 0) {
  stop("No variable bins were identified from the training split.")
}

variable_match_idx <- match(variable_bin_names, names(bin_ranges_all))
if (anyNA(variable_match_idx)) {
  stop("Could not align selected variable bins to genomic ranges.")
}
variable_bin_ranges <- bin_ranges_all[variable_match_idx]
names(variable_bin_ranges) <- variable_bin_names

raw_counts_by_split_lsi <- lapply(raw_counts_by_split_all, function(counts_matrix) {
  counts_matrix[variable_bin_names, , drop = FALSE]
})

cat(sprintf("Variable bins retained: %d\n", length(variable_bin_names)))

# ----------------------------------------------------------------------------
# Fit TRAIN RNA PCA and TRAIN ATAC bin LSI, then smooth the TRAIN split
# ----------------------------------------------------------------------------
train_cells <- split_cells$train
seurat_train <- seurat_obj[, train_cells]
seurat_train <- ensure_sparse_assay_counts(seurat_train, "RNA")
seurat_train <- ensure_sparse_assay_counts(seurat_train, "ATAC")
DefaultAssay(seurat_train) <- "RNA"

cat("\nBuilding RNA PCA from training data...\n")
rna_fit <- build_rna_pca_fit(
  seurat_train,
  pca_dims = pca_dims,
  nfeatures = n_variable_features
)
rna_scores_train <- rna_fit$train_scores
rownames(rna_scores_train) <- train_cells

cat("Building ATAC bin LSI from training data...\n")
atac_fit <- build_bin_lsi_fit(
  counts_train = raw_counts_by_split_lsi$train,
  feature_ranges = variable_bin_ranges,
  ncomp = lsi_dims,
  min_cutoff = "q0",
  genome = if (exists("GENOME")) GENOME else NULL
)

training_bin_names <- atac_fit$feature_names
training_bin_ranges <- atac_fit$feature_ranges
raw_counts_by_split_lsi <- lapply(raw_counts_by_split_lsi, function(counts_matrix) {
  counts_matrix[training_bin_names, , drop = FALSE]
})

if (identical(atac_bin_tile_mode, "dense")) {
  raw_counts_by_split_output <- raw_counts_by_split_all
  output_bin_ranges <- bin_ranges_all
} else {
  raw_counts_by_split_output <- raw_counts_by_split_lsi
  output_bin_ranges <- training_bin_ranges
}

cat(sprintf("Bins after LSI fitting: %d\n", length(training_bin_names)))

atac_scores_train <- atac_fit$train_scores
rownames(atac_scores_train) <- train_cells

rna_zs <- z_fit_cols(rna_scores_train)
atac_zs <- z_fit_cols(atac_scores_train)

rna_train_z <- z_apply_cols(rna_scores_train, rna_zs$mu, rna_zs$sd)
atac_train_z <- z_apply_cols(atac_scores_train, atac_zs$mu, atac_zs$sd)
joint_train <- cbind(rna_train_z, atac_train_z)

cat(sprintf("\nBuilding k-NN smoothing matrix (k=%d) for training...\n", k_neighbors))
A_smooth_train <- build_knn_smooth(
  scores = joint_train,
  cell_names = train_cells,
  k_smooth = k_neighbors,
  seed = seed
)

train_smoothed_atac <- smooth_atac_features(
  feature_counts = raw_counts_by_split_output$train,
  A_smooth = A_smooth_train
)

rna_counts_train <- GetAssayData(seurat_train, assay = "RNA", layer = "counts")
rna_counts_train <- ensure_dgCMatrix(rna_counts_train)
train_smoothed_rna <- smooth_rna_features(rna_counts_train, A_smooth_train)

train_transforms <- list(
  rna_fit = rna_fit,
  atac_fit = atac_fit,
  L = atac_fit$feature_loadings,
  idf = atac_fit$idf,
  training_bins = training_bin_names,
  training_bin_ranges = training_bin_ranges,
  output_bins = rownames(raw_counts_by_split_output$train),
  output_bin_ranges = output_bin_ranges,
  tile_mode = atac_bin_tile_mode,
  rna_zs = rna_zs,
  atac_zs = atac_zs,
  rna_z_mu = rna_zs$mu,
  rna_z_sd = rna_zs$sd,
  atac_z_mu = atac_zs$mu,
  atac_z_sd = atac_zs$sd,
  pca_dims = pca_dims,
  lsi_dims = lsi_dims,
  k_neighbors = k_neighbors,
  n_variable_features = n_variable_features,
  bin_size_bp = bin_size_bp,
  gene_window_kb = gene_window_kb,
  atac_normalization = "smooth_cpm_log1p",
  rna_normalization = "smooth_cpm_log1p"
)
saveRDS(train_transforms, file.path(ATAC_BIN_METACELL_OUTPUT_DIR, "train_transforms.rds"))
cat("[OK] Saved train_transforms.rds\n")

train_output <- list(
  rna_log1p = train_smoothed_rna$rna_log1p,
  rna_lib = train_smoothed_rna$rna_lib,
  atac_counts = train_smoothed_atac$atac_counts,
  atac_lib = train_smoothed_atac$atac_lib,
  atac_log1p = train_smoothed_atac$atac_log1p,
  rna_pca = rna_scores_train,
  atac_lsi = atac_scores_train,
  joint_space = joint_train,
  cells = train_cells,
  split_name = "train",
  processing_seed = seed,
  k_smooth = k_neighbors,
  pca_dims = pca_dims,
  lsi_dims = lsi_dims,
  atac_feature_type = ATAC_BIN_LABEL,
  bin_size_bp = bin_size_bp,
  atac_normalization = "smooth_cpm_log1p",
  rna_normalization = "smooth_cpm_log1p"
)
saveRDS(train_output, file.path(ATAC_BIN_METACELL_OUTPUT_DIR, "smoothed_train.rds"))
cat("[OK] Saved smoothed_train.rds\n")

# ----------------------------------------------------------------------------
# Project validation/test and smooth within each split only
# ----------------------------------------------------------------------------
for (split_name in c("validation", "test")) {
  cat(sprintf("\nProjecting and smoothing %s bins...\n", split_name))

  cells <- split_cells[[split_name]]
  seurat_split <- seurat_obj[, cells]
  seurat_split <- ensure_sparse_assay_counts(seurat_split, "RNA")
  DefaultAssay(seurat_split) <- "RNA"
  seurat_split <- Seurat::NormalizeData(seurat_split, verbose = FALSE)

  rna_scores_split <- project_rna_pca(seurat_split, rna_fit)
  rownames(rna_scores_split) <- cells

  split_counts_lsi <- raw_counts_by_split_lsi[[split_name]][training_bin_names, cells, drop = FALSE]
  atac_scores_split <- project_bin_lsi_from_counts(split_counts_lsi, atac_fit)
  rownames(atac_scores_split) <- cells

  rna_split_z <- z_apply_cols(rna_scores_split, rna_zs$mu, rna_zs$sd)
  atac_split_z <- z_apply_cols(atac_scores_split, atac_zs$mu, atac_zs$sd)
  joint_split <- cbind(rna_split_z, atac_split_z)

  A_smooth_split <- build_knn_smooth(
    scores = joint_split,
    cell_names = cells,
    k_smooth = k_neighbors,
    seed = seed
  )

  split_smoothed_atac <- smooth_atac_features(
    feature_counts = raw_counts_by_split_output[[split_name]][, cells, drop = FALSE],
    A_smooth = A_smooth_split
  )

  rna_counts_split <- GetAssayData(seurat_split, assay = "RNA", layer = "counts")
  rna_counts_split <- ensure_dgCMatrix(rna_counts_split)
  split_smoothed_rna <- smooth_rna_features(rna_counts_split, A_smooth_split)

  split_output <- list(
    rna_log1p = split_smoothed_rna$rna_log1p,
    rna_lib = split_smoothed_rna$rna_lib,
    atac_counts = split_smoothed_atac$atac_counts,
    atac_lib = split_smoothed_atac$atac_lib,
    atac_log1p = split_smoothed_atac$atac_log1p,
    rna_pca = rna_scores_split,
    atac_lsi = atac_scores_split,
    joint_space = joint_split,
    cells = cells,
    split_name = split_name,
    processing_seed = seed,
    k_smooth = k_neighbors,
    pca_dims = pca_dims,
    lsi_dims = lsi_dims,
    atac_feature_type = ATAC_BIN_LABEL,
    bin_size_bp = bin_size_bp,
    atac_normalization = "smooth_cpm_log1p",
    rna_normalization = "smooth_cpm_log1p"
  )

  saveRDS(
    split_output,
    file.path(ATAC_BIN_METACELL_OUTPUT_DIR, paste0("smoothed_", split_name, ".rds"))
  )
  cat(sprintf("[OK] Saved smoothed_%s.rds\n", split_name))
}

# ----------------------------------------------------------------------------
# Save bin metadata needed by combined Step 04
# ----------------------------------------------------------------------------
bin_metadata <- list(
  atac_feature_type = ATAC_BIN_LABEL,
  bin_size_bp = bin_size_bp,
  gene_window_kb = gene_window_kb,
  tile_mode = atac_bin_tile_mode,
  min_cutoff = ATAC_BIN_MIN_CUTOFF,
  bin_universe = bin_universe_label,
  n_seed_intervals = bin_seed_count,
  n_total_bins = length(bin_ranges_all),
  n_output_bins = length(output_bin_ranges),
  n_variable_bins = length(training_bin_names),
  bin_ranges = output_bin_ranges,
  target_genes = target_genes,
  gene_sets = gene_sets,
  source_seurat_file = input_file,
  atac_normalization = "smooth_cpm_log1p",
  rna_normalization = "smooth_cpm_log1p",
  created_at = Sys.time()
)
saveRDS(bin_metadata, file.path(ATAC_BIN_METACELL_OUTPUT_DIR, "bin_metadata.rds"))
cat("[OK] Saved bin_metadata.rds\n")

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("Combined bin metacell creation complete\n")
cat("=", rep("=", 70), "\n", sep = "")
cat(sprintf("Saved outputs under: %s\n", ATAC_BIN_METACELL_OUTPUT_DIR))
