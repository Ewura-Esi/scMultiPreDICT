# ============================================================================
# TEST CONFIGURATION - Dummy Dataset
# ============================================================================
# Auto-generated for testing the pipeline with synthetic data
#
# Portable by design: every path below is derived from THIS_FILE_DIR (this
# file's own location), not hardcoded to any one machine/clone location, so
# `export SCMULTIPREDICT_CONFIG=/any/clone/of/scMultiPreDICT/test_data/test_config.R`
# works for anyone who clones the repo.
# ============================================================================

#' Locate this file's own directory, whether it was `source()`d (the normal
#' case — run_pipeline.R sources whatever SCMULTIPREDICT_CONFIG points to) or
#' run directly via `Rscript test_data/test_config.R`.
.locate_this_file_dir <- function() {
  # Check source() frames FIRST: when this file is source()'d from another
  # script (the normal case — run_pipeline.R sources whatever
  # SCMULTIPREDICT_CONFIG points to), commandArgs(...)'s --file= reflects the
  # OUTER script, not this one, so it must not be checked first.
  ofiles <- Filter(Negate(is.null), lapply(sys.frames(), function(fr) fr$ofile))
  if (length(ofiles) > 0) {
    return(dirname(normalizePath(ofiles[[length(ofiles)]])))
  }
  # Not inside any source() call: this file itself is the top-level Rscript target.
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) == 1) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  stop("test_config.R: could not determine its own location — source() it or run it directly with Rscript, don't paste its body into an interactive session.")
}
THIS_FILE_DIR <- .locate_this_file_dir()

# ============================================================================
# SECTION 1: SAMPLE IDENTIFICATION
# ============================================================================
SAMPLE_NAME <- "dummy_test"
PROJECT_NAME <- "Pipeline_Test"

# ============================================================================
# SECTION 2: INPUT DATA PATHS
# ============================================================================
INPUT_MTX <- file.path(THIS_FILE_DIR, "dummy_multiome", "matrix.mtx.gz")
INPUT_FEATURES <- file.path(THIS_FILE_DIR, "dummy_multiome", "features.tsv.gz")
INPUT_BARCODES <- file.path(THIS_FILE_DIR, "dummy_multiome", "barcodes.tsv.gz")
INPUT_FRAGMENTS <- file.path(THIS_FILE_DIR, "dummy_multiome", "fragments.tsv.gz")

# ============================================================================
# SECTION 3: OUTPUT DIRECTORIES
# ============================================================================
BASE_OUTPUT_DIR <- file.path(THIS_FILE_DIR, "output")

# ============================================================================
# SECTION 3a: DIMENSIONALITY REDUCTION METHOD
# ============================================================================
DIM_REDUCTION_METHOD <- "pca_lsi"

DIMRED_METHOD_SUFFIX <- switch(
  DIM_REDUCTION_METHOD,
  "pca_lsi" = "pca_lsi",
  "wnn" = "wnn",
  "multivi" = "multivi",
  "scvi_peakvi" = "scvi_peakvi",
  DIM_REDUCTION_METHOD
)

# Derived output directories
OUTPUT_SEURAT_DIR <- file.path(BASE_OUTPUT_DIR, "seurat_obj", SAMPLE_NAME)
OUTPUT_SPLITS_DIR <- file.path(BASE_OUTPUT_DIR, "splits", SAMPLE_NAME)
OUTPUT_TARGET_GENES_DIR <- file.path(BASE_OUTPUT_DIR, "target_genes", SAMPLE_NAME)
OUTPUT_LATENT_DIR <- file.path(BASE_OUTPUT_DIR, "latent_spaces", SAMPLE_NAME)
OUTPUT_METACELLS_DIR <- file.path(BASE_OUTPUT_DIR, "metacells", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
OUTPUT_FEATURES_DIR <- file.path(BASE_OUTPUT_DIR, "features_extracted", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)

# ============================================================================
# SECTION 4: SPECIES/GENOME CONFIGURATION
# ============================================================================
SPECIES <- "mouse"

if (SPECIES == "mouse") {
  GENOME <- "mm10"
  ENSDB_PACKAGE <- "EnsDb.Mmusculus.v79"
  BSGENOME_PACKAGE <- "BSgenome.Mmusculus.UCSC.mm10"
  MT_PATTERN <- "^mt-"
}

if (SPECIES == "human") {
  GENOME <- "hg38"
  ENSDB_PACKAGE <- "EnsDb.Hsapiens.v86"
  BSGENOME_PACKAGE <- "BSgenome.Hsapiens.UCSC.hg38"
  MT_PATTERN <- "^MT-"
}

# ============================================================================
# SECTION 5: QUALITY CONTROL PARAMETERS
# ============================================================================
# QC thresholds - relaxed for synthetic data with ~150 genes/cell and ~750 ATAC counts

# RNA QC (using expected variable names)
QC_MIN_FEATURES_RNA <- 50        # Min genes per cell (synthetic data has ~150)
QC_MAX_FEATURES_RNA <- 6000      # Max genes per cell
QC_MAX_PERCENT_MT <- 50          # Max MT percentage
QC_MIN_COUNT_RNA <- 50           # Min RNA UMIs
QC_MAX_COUNT_RNA <- 100000       # Max RNA UMIs

# ATAC QC
QC_MIN_COUNT_ATAC <- 50          # Min ATAC fragments (synthetic data has ~750)
QC_MAX_COUNT_ATAC <- 100000      # Max ATAC fragments
QC_MAX_NUCLEOSOME_SIGNAL <- 100  # Max nucleosome signal (very permissive)
QC_MIN_TSS_ENRICHMENT <- 0       # Min TSS enrichment (synthetic data has 0-5)

# Gene filtering
QC_MIN_GENE_FRACTION <- 0.01     # Min fraction cells expressing gene

# Alias variables for backward compatibility
MIN_COUNTS_RNA <- QC_MIN_COUNT_RNA
MAX_COUNTS_RNA <- QC_MAX_COUNT_RNA
MIN_GENES <- QC_MIN_FEATURES_RNA
MAX_GENES <- QC_MAX_FEATURES_RNA
MAX_MT_PERCENT <- QC_MAX_PERCENT_MT
MIN_COUNTS_ATAC <- QC_MIN_COUNT_ATAC
MAX_COUNTS_ATAC <- QC_MAX_COUNT_ATAC
MIN_TSS_ENRICHMENT <- QC_MIN_TSS_ENRICHMENT
MIN_NUCLEOSOME_SIGNAL <- 0
MAX_NUCLEOSOME_SIGNAL <- QC_MAX_NUCLEOSOME_SIGNAL
MIN_CELLS_PER_GENE <- 3

# ============================================================================
# SECTION 6: DATA SPLITTING PARAMETERS
# ============================================================================
# Using expected variable names
SPLIT_TRAIN <- 0.70
SPLIT_VAL <- 0.20
SPLIT_TEST <- 0.10
SEED_SPLIT <- 2025

# Alias variables for backward compatibility
TRAIN_FRACTION <- SPLIT_TRAIN
VALIDATION_FRACTION <- SPLIT_VAL
TEST_FRACTION <- SPLIT_TEST

# ============================================================================
# SECTION 7: METACELL/KNN SMOOTHING PARAMETERS
# ============================================================================
PCA_DIMS <- 20
LSI_DIMS <- 20
N_VARIABLE_FEATURES <- 1000
K_NEIGHBORS <- 10
SEED_METACELL <- 2025

# ============================================================================
# SECTION 8: TARGET GENE CONFIGURATION
# ============================================================================
HVG_GENE_FILE <- file.path(THIS_FILE_DIR, "dummy_multiome", "target_genes", "target_genes_hvg_100.txt")
RANDOM_GENE_FILE <- file.path(THIS_FILE_DIR, "dummy_multiome", "target_genes", "target_genes_random_100.txt")

N_HVG_GENES <- 100
N_RANDOM_TARGET_GENES <- 100
SEED_FEATURES <- 123
RUN_TARGET_GENE_SELECTION <- FALSE

# ============================================================================
# SECTION 9: AUTOENCODER LATENT SPACE PATHS
# ============================================================================
MULTIVI_LATENT_PATH <- file.path(OUTPUT_LATENT_DIR, "latent_multivi_all.csv")
SCVI_LATENT_PATH <- file.path(OUTPUT_LATENT_DIR, "latent_scvi_rna_all.csv")
PEAKVI_LATENT_PATH <- file.path(OUTPUT_LATENT_DIR, "latent_peakvi_atac_all.csv")

# ============================================================================
# SECTION 10: FEATURE EXTRACTION PARAMETERS
# ============================================================================
GENE_WINDOW_KB <- 250
MIN_PEAKS_PER_GENE <- 1  # Relaxed for synthetic data
N_HVG_FEATURES <- 50

METACELL_PARAM_DIR <- paste0("k", K_NEIGHBORS)
FEATURE_PARAM_DIR <- paste0("w", GENE_WINDOW_KB, "kb_hvg", N_HVG_FEATURES)
OUTPUT_METACELLS_DIR <- file.path(
  BASE_OUTPUT_DIR, "metacells", SAMPLE_NAME, DIMRED_METHOD_SUFFIX, METACELL_PARAM_DIR
)
OUTPUT_FEATURES_DIR <- file.path(
  BASE_OUTPUT_DIR, "features_extracted", SAMPLE_NAME, DIMRED_METHOD_SUFFIX,
  METACELL_PARAM_DIR, FEATURE_PARAM_DIR
)

# ============================================================================
# SECTION 11: MODEL TRAINING PARAMETERS
# ============================================================================
MODEL_GENE_SET <- "both"
SEED_MODEL <- 123
RF_N_TREES <- 100
SAVE_TRAINED_MODELS <- FALSE
GENES_PER_BATCH <- 1
RF_NUM_THREADS <- 1
LINEAR_MODEL_PARAM_DIR <- paste0("rf", RF_N_TREES, "_seed", SEED_MODEL)
ATAC_FEATURE_APPROACH_LABEL <- "peak_approach"

XGB_NROUNDS <- 10
XGB_MAX_DEPTH <- 3
XGB_ETA <- 0.1
XGB_SUBSAMPLE <- 0.8
XGB_COLSAMPLE_BYTREE <- 0.8
XGB_MIN_CHILD_WEIGHT <- 1
XGB_EARLY_STOPPING_ROUNDS <- 3
XGB_NUM_THREADS <- 1

# Neural network settings
NN_HIDDEN_UNITS <- 64
NN_N_HIDDEN_LAYERS <- 2
NN_DROPOUT_RATE <- 0.1
NN_LEARNING_RATE <- 0.001
NN_BATCH_SIZE <- 32
NN_MAX_EPOCHS <- 10
NN_EARLY_STOP_PATIENCE <- 5

NN_USE_GRID_SEARCH <- FALSE
NN_GRID_UNITS <- c(64)
NN_GRID_DROPOUT <- c(0.1)
NN_GRID_BATCH <- c(32)

CONDA_ENV_NAME <- "r-bioc-43"

# ============================================================================
# SECTION 12: COMPUTATIONAL RESOURCES
# ============================================================================
N_CORES <- 4
MAX_CORES_TRAINING <- 4
USE_DISK_BACKED <- FALSE

# ============================================================================
# SECTION 13: RESULTS OUTPUT DIRECTORIES
# ============================================================================
BASE_RESULTS_DIR <- file.path(BASE_OUTPUT_DIR, "results")

NN_ARCH_LABEL <- switch(
  as.character(NN_N_HIDDEN_LAYERS),
  "2" = "shallow",
  "3" = "medium",
  "4" = "deep",
  "5" = "very_deep",
  paste0(NN_N_HIDDEN_LAYERS, "layer")
)

OUTPUT_MODELS_LINEAR_DIR <- file.path(
  BASE_RESULTS_DIR, "models/LINEAR_AND_TREE_BASED", SAMPLE_NAME,
  DIMRED_METHOD_SUFFIX, METACELL_PARAM_DIR, FEATURE_PARAM_DIR,
  LINEAR_MODEL_PARAM_DIR, ATAC_FEATURE_APPROACH_LABEL
)
OUTPUT_MODELS_NN_DIR <- file.path(
  BASE_RESULTS_DIR, "models/NEURAL_NETWORKS", SAMPLE_NAME,
  DIMRED_METHOD_SUFFIX, METACELL_PARAM_DIR, FEATURE_PARAM_DIR,
  NN_ARCH_LABEL, ATAC_FEATURE_APPROACH_LABEL
)

# Backward-compatible names used by the original dummy fixture helpers.
OUTPUT_LINEAR_RESULTS_DIR <- OUTPUT_MODELS_LINEAR_DIR
OUTPUT_NN_RESULTS_DIR <- OUTPUT_MODELS_NN_DIR

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

create_output_directories <- function() {
  dirs <- c(
    OUTPUT_SEURAT_DIR,
    OUTPUT_SPLITS_DIR,
    OUTPUT_TARGET_GENES_DIR,
    OUTPUT_LATENT_DIR,
    OUTPUT_METACELLS_DIR,
    OUTPUT_FEATURES_DIR,
    OUTPUT_LINEAR_RESULTS_DIR,
    OUTPUT_NN_RESULTS_DIR
  )
  for (d in dirs) {
    if (!dir.exists(d)) {
      dir.create(d, recursive = TRUE, showWarnings = FALSE)
    }
  }
}

print_config <- function() {
  cat("\n[CONFIG] Loaded configuration for sample:", SAMPLE_NAME, "\n")
  cat("[CONFIG] Species:", SPECIES, "| Genome:", GENOME, "\n")
  cat("[CONFIG] Dimensionality Reduction:", DIM_REDUCTION_METHOD, "\n")
  cat("[CONFIG] Use print_config() for full configuration\n\n")
}

#' Load appropriate annotation packages
load_annotation_packages <- function() {
  if (SPECIES == "mouse") {
    suppressPackageStartupMessages({
      library(EnsDb.Mmusculus.v79)
      library(BSgenome.Mmusculus.UCSC.mm10)
    })
  } else if (SPECIES == "human") {
    suppressPackageStartupMessages({
      library(EnsDb.Hsapiens.v86)
      library(BSgenome.Hsapiens.UCSC.hg38)
    })
  }
}

#' Get EnsDb object based on species
get_ensdb <- function() {
  if (SPECIES == "mouse") {
    return(EnsDb.Mmusculus.v79::EnsDb.Mmusculus.v79)
  } else if (SPECIES == "human") {
    return(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86)
  }
}

print_output_directories <- function() {
  cat("\n[CONFIG] Output directories:\n")
  cat("  Seurat:    ", OUTPUT_SEURAT_DIR, "\n")
  cat("  Splits:    ", OUTPUT_SPLITS_DIR, "\n")
  cat("  Metacells: ", OUTPUT_METACELLS_DIR, "\n")
  cat("  Features:  ", OUTPUT_FEATURES_DIR, "\n")
  cat("  Linear:    ", OUTPUT_LINEAR_RESULTS_DIR, "\n")
  cat("  NN:        ", OUTPUT_NN_RESULTS_DIR, "\n\n")
}

validate_config <- function() {
  errors <- character(0)
  
  if (!file.exists(path.expand(INPUT_MTX))) {
    errors <- c(errors, paste("INPUT_MTX not found:", INPUT_MTX))
  }
  if (!file.exists(path.expand(INPUT_FEATURES))) {
    errors <- c(errors, paste("INPUT_FEATURES not found:", INPUT_FEATURES))
  }
  if (!file.exists(path.expand(INPUT_BARCODES))) {
    errors <- c(errors, paste("INPUT_BARCODES not found:", INPUT_BARCODES))
  }
  if (!file.exists(path.expand(INPUT_FRAGMENTS))) {
    errors <- c(errors, paste("INPUT_FRAGMENTS not found:", INPUT_FRAGMENTS))
  }
  
  if (length(errors) > 0) {
    cat("\n[CONFIG ERROR] The following issues were found:\n")
    for (e in errors) {
      cat("  -", e, "\n")
    }
    cat("\n")
    return(FALSE)
  }
  return(TRUE)
}

# Mark config as loaded
CONFIG_LOADED <- TRUE

# Print configuration summary
print_config()
