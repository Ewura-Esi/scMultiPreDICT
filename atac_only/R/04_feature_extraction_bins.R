# ============================================================================
# Step_040b: Automated gene-specific feature extraction using TSS ATAC bins
# ============================================================================
# Purpose: create per-gene feature matrices where the ATAC predictors are
# fixed-width bins around the gene TSS instead of called peaks.
#
# INPUTS
# - Bin-native metacell outputs from 03_metacell_creation_bins.R
#   Both atac_log1p and rna_log1p are already:
#     raw counts → kNN smooth → CPM → log1p
#   This matches smooth_expression() in the peak approach exactly.
#
# PROCESSING PER GENE
# 1. Extract bin-level atac_log1p for bins overlapping the TSS window.
# 2. Align to the common bin set across train / val / test.
# 3. Per-tile min-max scaling: fit on TRAINING cells, apply to all splits.
# 4. Assign positional labels (L1, L2 … upstream; R1, R2 … downstream of TSS).
# 5. Extract RNA targets directly from rna_log1p — no further transformation.
#
# OUTPUTS (saved per gene set under ATAC_BIN_FEATURES_OUTPUT_DIR)
# - gene_specific_features.rds
# - gene_features_metadata.csv
# - feature_extraction_params.rds
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(GenomeInfoDb)
  library(Matrix)
})

# ----------------------------------------------------------------------------
# Load configuration
# ----------------------------------------------------------------------------
get_script_dir <- function() {
  sourced_files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
  if (length(sourced_files) > 0)
    return(dirname(normalizePath(sourced_files[[length(sourced_files)]], mustWork = FALSE)))
  args     <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0)
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)))
  "."
}
script_dir <- get_script_dir()

env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
if (nchar(env_config) > 0) {
  config_path <- normalizePath(env_config, mustWork = FALSE)
} else {
  config_path <- file.path(script_dir, "config_template.R")
  if (!file.exists(config_path)) config_path <- "config_template.R"
}
if (!file.exists(config_path))
  stop("Configuration file not found: ", config_path,
       "\n  Tip: set SCMULTIPREDICT_CONFIG=/path/to/your/config.R")

cat("Loading configuration from:", config_path, "\n")
source(config_path)

if (exists("load_annotation_packages", inherits = TRUE) &&
    is.function(get("load_annotation_packages", inherits = TRUE)))
  load_annotation_packages()

source(file.path(script_dir, "..", "..", "shared", "R", "binning_utils.R"))

if (exists("create_output_directories", inherits = TRUE) &&
    is.function(get("create_output_directories", inherits = TRUE)))
  create_output_directories()

# ----------------------------------------------------------------------------
# Resolve bin-specific paths and thresholds
# ----------------------------------------------------------------------------
if (!exists("ATAC_BIN_SIZE_BP")) ATAC_BIN_SIZE_BP <- 500L
if (!exists("ATAC_BIN_LABEL"))
  ATAC_BIN_LABEL <- sprintf("bins_%dbp_tss", as.integer(ATAC_BIN_SIZE_BP))

if (!exists("ATAC_FEATURES_MIN_BINS_PER_GENE")) {
  ATAC_FEATURES_MIN_BINS_PER_GENE <-
    if (exists("MIN_BINS_PER_GENE"))                     MIN_BINS_PER_GENE
    else if (exists("ATAC_FEATURES_MIN_PEAKS_PER_GENE")) ATAC_FEATURES_MIN_PEAKS_PER_GENE
    else if (exists("MIN_PEAKS_PER_GENE"))               MIN_PEAKS_PER_GENE
    else                                                 1L
}

base_metacell_dir <- if (exists("ATAC_METACELL_OUTPUT_DIR")) {
  ATAC_METACELL_OUTPUT_DIR
} else if (exists("OUTPUT_METACELLS_DIR")) {
  OUTPUT_METACELLS_DIR
} else {
  file.path(".", "metacells")
}

base_features_dir <- if (exists("ATAC_FEATURES_OUTPUT_DIR")) {
  ATAC_FEATURES_OUTPUT_DIR
} else if (exists("OUTPUT_FEATURES_DIR")) {
  OUTPUT_FEATURES_DIR
} else {
  file.path(".", "features")
}

if (!exists("ATAC_BIN_METACELL_INPUT_DIR"))
  ATAC_BIN_METACELL_INPUT_DIR  <- file.path(base_metacell_dir, ATAC_BIN_LABEL)
if (!exists("ATAC_BIN_FEATURES_OUTPUT_DIR"))
  ATAC_BIN_FEATURES_OUTPUT_DIR <- file.path(base_features_dir, ATAC_BIN_LABEL)

ATAC_BIN_METACELL_INPUT_DIR  <- path.expand(ATAC_BIN_METACELL_INPUT_DIR)
ATAC_BIN_FEATURES_OUTPUT_DIR <- path.expand(ATAC_BIN_FEATURES_OUTPUT_DIR)
dir.create(ATAC_BIN_FEATURES_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ----------------------------------------------------------------------------
# Load the bin-metacell bundle and genomic annotation
# ----------------------------------------------------------------------------
bundle <- load_bin_metacell_bundle(ATAC_BIN_METACELL_INPUT_DIR)
if (is.null(bundle$train$rna_log1p))
  stop("Bin metacell outputs do not contain RNA targets. Re-run 03_metacell_creation_bins.R.")

feature_ranges    <- bundle$metadata$bin_ranges
gene_sets         <- bundle$metadata$gene_sets
gene_window_kb    <- as.integer(bundle$metadata$gene_window_kb)
bin_size_bp       <- as.integer(bundle$metadata$bin_size_bp)
min_bins_per_gene <- as.integer(ATAC_FEATURES_MIN_BINS_PER_GENE)

cat("\n=== Extracting gene annotations ===\n")

gene_annotation <- NULL
if (exists("INPUT_SEURAT_SPLITS") &&
    nzchar(INPUT_SEURAT_SPLITS) &&
    file.exists(path.expand(INPUT_SEURAT_SPLITS))) {
  split_seurat_file <- path.expand(INPUT_SEURAT_SPLITS)
  split_seurat_obj <- readRDS(split_seurat_file)
  gene_annotation <- tryCatch(
    Annotation(split_seurat_obj[["ATAC"]]),
    error = function(e) NULL
  )
}

if (!is.null(gene_annotation) && length(gene_annotation) > 0) {
  cat(sprintf("Using annotation attached to ATAC assay: %d entries\n", length(gene_annotation)))
} else {
  ensdb <- get_ensdb_from_config_fallback()
  gene_annotation <- GetGRangesFromEnsDb(ensdb = ensdb)

  if (SPECIES == "mouse") {
    seqlevels(gene_annotation) <- paste0("chr", seqlevels(gene_annotation))
  } else {
    seqlevelsStyle(gene_annotation) <- "UCSC"
  }

  cat(sprintf("Using EnsDb fallback annotation: %d entries\n", length(gene_annotation)))
}

harmonized      <- harmonize_annotation_to_features(gene_annotation, feature_ranges)
gene_annotation <- harmonized$gene_annotation
feature_ranges  <- harmonized$feature_ranges

# Null-coalescing helper
`%||%` <- function(a, b) if (!is.null(a)) a else b

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 040b: Feature Extraction (ATAC-only bins)\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat(sprintf("Input dir:            %s\n", ATAC_BIN_METACELL_INPUT_DIR))
cat(sprintf("Output dir:           %s\n", ATAC_BIN_FEATURES_OUTPUT_DIR))
cat(sprintf("ATAC feature type:    %s\n", bundle$metadata$atac_feature_type))
cat(sprintf("Bin size:             %d bp\n", bin_size_bp))
cat(sprintf("TSS window:           +/- %d kb (symmetric around TSS)\n", gene_window_kb))
cat(sprintf("Minimum bins/gene:    %d\n", min_bins_per_gene))
cat(sprintf("ATAC values:          %s\n", bundle$metadata$atac_normalization %||% "smooth_cpm_log1p"))
cat(sprintf("RNA values:           %s (used directly, no extra transform)\n",
            bundle$metadata$rna_normalization  %||% "smooth_cpm_log1p"))
cat(sprintf("Per-tile scaling:     min-max (fit on train only)\n"))
cat(sprintf("Positional labels:    L<n> upstream / R<n> downstream of TSS\n\n"))

# ----------------------------------------------------------------------------
# Process each target gene set separately (HVG / Random)
# ----------------------------------------------------------------------------
for (set_name in names(gene_sets)) {
  cat(sprintf("\n>>> Processing gene set: %s <<<\n", set_name))
  cat(paste(rep("-", 70), collapse = ""), "\n")

  target_genes   <- gene_sets[[set_name]]
  set_output_dir <- file.path(ATAC_BIN_FEATURES_OUTPUT_DIR, set_name)
  dir.create(set_output_dir, recursive = TRUE, showWarnings = FALSE)

  # Map each target gene to bins whose centres fall inside its TSS window
  mapping_info <- build_gene_to_feature_names(
    feature_ranges  = feature_ranges,
    gene_annotation = gene_annotation,
    target_genes    = target_genes,
    gene_window_kb  = gene_window_kb
  )

  gene_to_bin_names <- mapping_info$gene_to_feature_names
  valid_genes       <- names(gene_to_bin_names)[lengths(gene_to_bin_names) >= min_bins_per_gene]
  gene_to_bin_names <- gene_to_bin_names[valid_genes]

  cat(sprintf("Genes with >= %d bins: %d\n", min_bins_per_gene, length(gene_to_bin_names)))

  gene_features     <- list()
  n_genes           <- length(gene_to_bin_names)
  progress_interval <- max(1L, floor(max(1L, n_genes) / 20L))

  for (i in seq_along(gene_to_bin_names)) {
    gene_name      <- names(gene_to_bin_names)[i]
    gene_bin_names <- gene_to_bin_names[[i]]

    if (i %% progress_interval == 0 || i == n_genes)
      cat(sprintf("  [%d/%d] %.1f%% complete\r", i, n_genes, 100 * i / n_genes))

    # ------------------------------------------------------------------
    # 1. Extract cells × bins (atac_log1p already smooth → CPM → log1p)
    # ------------------------------------------------------------------
    train_bins <- extract_feature_matrix_by_name(gene_bin_names, bundle$train)
    val_bins   <- extract_feature_matrix_by_name(gene_bin_names, bundle$validation)
    test_bins  <- extract_feature_matrix_by_name(gene_bin_names, bundle$test)

    if (is.null(train_bins) || is.null(val_bins) || is.null(test_bins)) next

    # ------------------------------------------------------------------
    # 2. Align to the common bin set present in all three splits
    # ------------------------------------------------------------------
    common_bins <- Reduce(intersect,
                          list(colnames(train_bins), colnames(val_bins), colnames(test_bins)))
    if (length(common_bins) < min_bins_per_gene) next

    train_bins <- train_bins[, common_bins, drop = FALSE]
    val_bins   <- val_bins[,   common_bins, drop = FALSE]
    test_bins  <- test_bins[,  common_bins, drop = FALSE]

    # ------------------------------------------------------------------
    # 3. Per-tile min-max scaling
    #    Fit on training cells; apply SAME rule to val/test (no leakage).
    # ------------------------------------------------------------------
    scaled     <- fit_minmax_from_train(train_bins, val_bins, test_bins)
    train_bins <- scaled$train_scaled
    val_bins   <- scaled$val_scaled
    test_bins  <- scaled$test_scaled

    # ------------------------------------------------------------------
    # 4. Positional labels — L1, L2 … upstream / R1, R2 … downstream
    #    Strand-aware: L = 5' upstream, R = 3' downstream of TSS.
    # ------------------------------------------------------------------
    pos_labels <- assign_tss_relative_labels(
      bin_names       = common_bins,
      gene_name       = gene_name,
      gene_annotation = gene_annotation,
      feature_ranges  = feature_ranges,
      bin_size_bp     = bin_size_bp
    )

    colnames(train_bins) <- pos_labels[common_bins]
    colnames(val_bins)   <- pos_labels[common_bins]
    colnames(test_bins)  <- pos_labels[common_bins]

    # Label → original genomic bin name (for interpretation / plotting)
    label_map <- data.frame(
      positional_label  = pos_labels[common_bins],
      original_bin_name = common_bins,
      row.names         = NULL,
      stringsAsFactors  = FALSE
    )

    # ------------------------------------------------------------------
    # 5. RNA targets — already smooth → CPM → log1p from step 03.
    #    Use directly with no further transformation.
    # ------------------------------------------------------------------
    train_y <- extract_gene_expression_from_split(gene_name, bundle$train)
    val_y   <- extract_gene_expression_from_split(gene_name, bundle$validation)
    test_y  <- extract_gene_expression_from_split(gene_name, bundle$test)

    if (is.null(train_y) || is.null(val_y) || is.null(test_y)) next

    # ------------------------------------------------------------------
    # 6. Store gene entry
    # ------------------------------------------------------------------
    gene_features[[gene_name]] <- list(
      gene_name          = gene_name,
      atac_feature_type  = bundle$metadata$atac_feature_type,
      bin_size_bp        = bin_size_bp,
      n_bins             = length(common_bins),
      n_atac_features    = length(common_bins),
      n_total_features   = length(common_bins),
      atac_feature_names = pos_labels[common_bins],   # positional labels as col names
      bin_label_map      = label_map,                 # label ↔ genomic coords lookup
      minmax_params      = list(                      # stored for reproducibility
        tile_min = scaled$tile_min,
        tile_max = scaled$tile_max
      ),
      train      = list(X = train_bins, y = train_y, cells = bundle$train$cells),
      validation = list(X = val_bins,   y = val_y,   cells = bundle$validation$cells),
      test       = list(X = test_bins,  y = test_y,  cells = bundle$test$cells)
    )
  }
  cat("\n")

  gene_features <- gene_features[!vapply(gene_features, is.null, logical(1))]
  cat(sprintf("Successfully extracted features for %d genes\n", length(gene_features)))

  if (length(gene_features) > 0) {
    bins_summary <- vapply(gene_features, function(x) x$n_bins, numeric(1))
    cat(sprintf("Median bins per gene: %.0f\n", median(bins_summary)))
    cat(sprintf("Range:               [%d, %d]\n", min(bins_summary), max(bins_summary)))
  }

  # Save gene feature list
  saveRDS(gene_features, file.path(set_output_dir, "gene_specific_features.rds"))
  cat(sprintf("Saved: %s\n", file.path(set_output_dir, "gene_specific_features.rds")))

  # Save per-gene metadata CSV
  if (length(gene_features) > 0) {
    feature_metadata <- data.frame(
      gene_name        = names(gene_features),
      n_bins           = vapply(gene_features, function(x) x$n_bins,             numeric(1)),
      n_total_features = vapply(gene_features, function(x) x$n_total_features,   numeric(1)),
      n_train_cells    = vapply(gene_features, function(x) nrow(x$train$X),      numeric(1)),
      n_val_cells      = vapply(gene_features, function(x) nrow(x$validation$X), numeric(1)),
      n_test_cells     = vapply(gene_features, function(x) nrow(x$test$X),       numeric(1)),
      stringsAsFactors = FALSE
    )
    write.csv(feature_metadata,
              file.path(set_output_dir, "gene_features_metadata.csv"),
              row.names = FALSE)
    cat(sprintf("Saved metadata: %s\n",
                file.path(set_output_dir, "gene_features_metadata.csv")))
  }

  # Save extraction parameter record
  saveRDS(
    list(
      gene_set           = set_name,
      feature_type       = "ATAC_only_bins",
      atac_feature_type  = bundle$metadata$atac_feature_type,
      bin_size_bp        = bin_size_bp,
      gene_window_kb     = gene_window_kb,
      min_bins_per_gene  = min_bins_per_gene,
      atac_normalization = "smooth_cpm_log1p",
      rna_normalization  = "smooth_cpm_log1p",
      per_tile_scaling   = "minmax_fit_on_train",
      positional_labels  = "L<n>_upstream_R<n>_downstream_of_TSS",
      n_genes_extracted  = length(gene_features),
      extraction_date    = Sys.time()
    ),
    file.path(set_output_dir, "feature_extraction_params.rds")
  )
  cat(sprintf("Saved parameters: %s\n",
              file.path(set_output_dir, "feature_extraction_params.rds")))
}

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("ATAC-only bin feature extraction complete\n")
cat("=", rep("=", 70), "\n", sep = "")
