# ============================================================================
# TEST CONFIGURATION - Dummy Dataset
# ============================================================================
# Auto-generated for testing the pipeline with synthetic data
# ============================================================================

# ============================================================================
# SECTION 1: SAMPLE IDENTIFICATION
# ============================================================================
SAMPLE_NAME <- "dummy_test"
PROJECT_NAME <- "Pipeline_Test"

# ============================================================================
# SECTION 2: INPUT DATA PATHS
# ============================================================================
INPUT_MTX <- "/gpfs/Home/evm5863/PROJECTS/2025.PERTURBATION_MODELLING/Github_Copy_Changed_to_Run_Serially/scMultiPreDICT/test_data/dummy_multiome/matrix.mtx.gz"
INPUT_FEATURES <- "/gpfs/Home/evm5863/PROJECTS/2025.PERTURBATION_MODELLING/Github_Copy_Changed_to_Run_Serially/scMultiPreDICT/test_data/dummy_multiome/features.tsv.gz"
INPUT_BARCODES <- "/gpfs/Home/evm5863/PROJECTS/2025.PERTURBATION_MODELLING/Github_Copy_Changed_to_Run_Serially/scMultiPreDICT/test_data/dummy_multiome/barcodes.tsv.gz"
INPUT_FRAGMENTS <- "/gpfs/Home/evm5863/PROJECTS/2025.PERTURBATION_MODELLING/Github_Copy_Changed_to_Run_Serially/scMultiPreDICT/test_data/dummy_multiome/fragments.tsv.gz"

# ============================================================================
# SECTION 3: OUTPUT DIRECTORIES
# ============================================================================
BASE_OUTPUT_DIR <- "/gpfs/Home/evm5863/PROJECTS/2025.PERTURBATION_MODELLING/Github_Copy_Changed_to_Run_Serially/scMultiPreDICT/test_data/output/"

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
HVG_GENE_FILE <- "/gpfs/Home/evm5863/PROJECTS/2025.PERTURBATION_MODELLING/Github_Copy_Changed_to_Run_Serially/scMultiPreDICT/test_data/dummy_multiome/target_genes/target_genes_hvg_100.txt"
RANDOM_GENE_FILE <- "/gpfs/Home/evm5863/PROJECTS/2025.PERTURBATION_MODELLING/Github_Copy_Changed_to_Run_Serially/scMultiPreDICT/test_data/dummy_multiome/target_genes/target_genes_random_100.txt"

N_HVG_GENES <- 100
SEED_FEATURES <- 123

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

# ============================================================================
# SECTION 11: MODEL TRAINING PARAMETERS
# ============================================================================
MODEL_GENE_SET <- "both"
SEED_MODEL <- 123
RF_N_TREES <- 100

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

OUTPUT_LINEAR_RESULTS_DIR <- file.path(BASE_RESULTS_DIR, "linear_models", SAMPLE_NAME, DIMRED_METHOD_SUFFIX)
OUTPUT_NN_RESULTS_DIR <- file.path(BASE_RESULTS_DIR, "neural_network", SAMPLE_NAME, DIMRED_METHOD_SUFFIX, NN_ARCH_LABEL)

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

create_output_directories <- function() {
  dirs <- c(
    OUTPUT_SEURAT_DIR,
    OUTPUT_SPLITS_DIR,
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
