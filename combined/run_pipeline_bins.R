#!/usr/bin/env Rscript
# ============================================================================
# scMultiPreDICT - Combined Bin Pipeline Runner
# ============================================================================
# This wrapper runs the combined RNA+ATAC pipeline with TSS-centered fixed-
# width ATAC bins in place of peak features. The current bin-native combined
# metacell implementation is available for the PCA+LSI branch.
#
# Pipeline Steps:
#   1. Quality Control
#   2. Data Splitting + target gene resolution
#   3. Metacell Creation (RNA PCA + ATAC bin LSI)
#   4. Feature Extraction (ATAC bins + RNA HVGs)
#   5. Model Training (Linear + Random Forest)
#   6. Neural Network Training
#
# The wrapper builds a temporary overlay config so that bin outputs are written
# to dedicated subdirectories and downstream model scripts read the bin feature
# files rather than the peak feature files.
# ============================================================================

args <- commandArgs(trailingOnly = TRUE)

config_path <- "config.R"
start_step <- 1
stop_step <- 6
specific_steps <- NULL

i <- 1
while (i <= length(args)) {
  if (args[i] == "--config") {
    config_path <- args[i + 1]
    i <- i + 2
  } else if (args[i] == "--start") {
    start_step <- as.integer(args[i + 1])
    i <- i + 2
  } else if (args[i] == "--stop") {
    stop_step <- as.integer(args[i + 1])
    i <- i + 2
  } else if (args[i] == "--steps") {
    specific_steps <- as.integer(strsplit(args[i + 1], ",")[[1]])
    i <- i + 2
  } else if (args[i] == "--help") {
    cat("\nscMultiPreDICT Combined Bin Pipeline Runner\n\n")
    cat("Usage:\n")
    cat("  Rscript run_pipeline_bins.R [options]\n\n")
    cat("Options:\n")
    cat("  --config PATH    Path to base config file (default: config.R)\n")
    cat("  --start N        Start from step N (default: 1)\n")
    cat("  --stop N         Stop after step N (default: 6)\n")
    cat("  --steps N,M,...  Run only specific steps\n")
    cat("  --help           Show this help message\n\n")
    cat("Steps:\n")
    cat("  1: Quality Control\n")
    cat("  2: Data Splitting + target genes\n")
    cat("  3: Metacell Creation (RNA PCA + ATAC bins)\n")
    cat("  4: Feature Extraction (ATAC bins + RNA HVGs)\n")
    cat("  5: Model Training (Linear + RF)\n")
    cat("  6: Neural Network Training\n\n")
    cat("Note: the combined bin runner currently supports DIM_REDUCTION_METHOD = 'pca_lsi' only.\n\n")
    quit(status = 0)
  } else {
    i <- i + 1
  }
}

cat("\n")
cat("============================================================\n")
cat("               scMultiPreDICT Combined Bin Runner           \n")
cat("                                                            \n")
cat("    Gene Expression Prediction from RNA + TSS ATAC Bins     \n")
cat("============================================================\n")
cat("\n")

if (!file.exists(config_path)) {
  stop("Config file not found: ", config_path,
       "\nPlease point --config to your dataset-specific config.R")
}

create_bin_overlay_config <- function(base_config_path) {
  base_config_path <- normalizePath(base_config_path)
  base_config_quoted <- encodeString(base_config_path, quote = '"')

  overlay_lines <- c(
    sprintf("source(%s)", base_config_quoted),
    "",
    "BIN_WORKFLOW_ACTIVE <- TRUE",
    "if (!exists(\"ATAC_BIN_SIZE_BP\")) ATAC_BIN_SIZE_BP <- 500L",
    "if (!exists(\"ATAC_BIN_LABEL\")) ATAC_BIN_LABEL <- sprintf(\"bins_%dbp_tss\", as.integer(ATAC_BIN_SIZE_BP))",
    "if (!exists(\"NN_ARCH_LABEL\")) NN_ARCH_LABEL <- switch(as.character(NN_N_HIDDEN_LAYERS), \"1\" = \"One_hidden_layer\", \"2\" = \"Two_hidden_layer\", \"3\" = \"Three_hidden_layer\", paste0(NN_N_HIDDEN_LAYERS, \"_hidden_layer\"))",
    "set_linear_model_feature_arm <- function(model_dir, feature_arm) {",
    "  current_leaf <- basename(model_dir)",
    "  if (identical(current_leaf, \"peak_approach\") || grepl(\"^bins_[0-9]+bp_\", current_leaf)) {",
    "    return(file.path(dirname(model_dir), feature_arm))",
    "  }",
    "  file.path(model_dir, feature_arm)",
    "}",
    "set_nn_model_feature_arm <- function(model_dir, arch_label, feature_arm) {",
    "  current_leaf <- basename(model_dir)",
    "  is_feature_arm <- identical(current_leaf, \"peak_approach\") || grepl(\"^bins_[0-9]+bp_\", current_leaf)",
    "  if (is_feature_arm) {",
    "    return(file.path(dirname(model_dir), feature_arm))",
    "  }",
    "  if (identical(current_leaf, arch_label)) {",
    "    return(file.path(model_dir, feature_arm))",
    "  }",
    "  file.path(model_dir, arch_label, feature_arm)",
    "}",
    "ATAC_FEATURE_APPROACH_LABEL <- ATAC_BIN_LABEL",
    "if (!exists(\"ATAC_BIN_METACELL_OUTPUT_DIR\")) ATAC_BIN_METACELL_OUTPUT_DIR <- file.path(OUTPUT_METACELLS_DIR, ATAC_BIN_LABEL)",
    "if (!exists(\"ATAC_BIN_METACELL_INPUT_DIR\")) ATAC_BIN_METACELL_INPUT_DIR <- ATAC_BIN_METACELL_OUTPUT_DIR",
    "if (!exists(\"ATAC_BIN_FEATURES_OUTPUT_DIR\")) ATAC_BIN_FEATURES_OUTPUT_DIR <- file.path(OUTPUT_FEATURES_DIR, ATAC_BIN_LABEL)",
    "OUTPUT_FEATURES_DIR <- ATAC_BIN_FEATURES_OUTPUT_DIR",
    "if (exists(\"OUTPUT_MODELS_LINEAR_DIR\", inherits = TRUE)) OUTPUT_MODELS_LINEAR_DIR <- set_linear_model_feature_arm(OUTPUT_MODELS_LINEAR_DIR, ATAC_BIN_LABEL)",
    "if (exists(\"OUTPUT_MODELS_NN_DIR\", inherits = TRUE)) OUTPUT_MODELS_NN_DIR <- set_nn_model_feature_arm(OUTPUT_MODELS_NN_DIR, NN_ARCH_LABEL, ATAC_BIN_LABEL)",
    "if (exists(\"OUTPUT_FIGURES_DIR\", inherits = TRUE)) OUTPUT_FIGURES_DIR <- file.path(OUTPUT_FIGURES_DIR, ATAC_BIN_LABEL)"
  )

  overlay_path <- tempfile("scmultipredict_combined_bins_", fileext = ".R")
  writeLines(overlay_lines, overlay_path)
  overlay_path
}

base_config_path <- normalizePath(config_path)
bin_config_path <- create_bin_overlay_config(base_config_path)
on.exit(unlink(bin_config_path), add = TRUE)
Sys.setenv(SCMULTIPREDICT_CONFIG = bin_config_path)

source(bin_config_path)

if (!exists("print_config") || !is.function(print_config)) {
  print_config <- function() {
    cat("[INFO] Config summary printer is not available in this config.\n")
  }
}
print_config()

if (!identical(as.character(DIM_REDUCTION_METHOD), "pca_lsi")) {
  stop("The combined bin runner currently supports DIM_REDUCTION_METHOD = 'pca_lsi' only.")
}

# Ensure bin-specific output roots exist before steps run.
dir.create(path.expand(ATAC_BIN_METACELL_OUTPUT_DIR), recursive = TRUE, showWarnings = FALSE)
dir.create(path.expand(ATAC_BIN_FEATURES_OUTPUT_DIR), recursive = TRUE, showWarnings = FALSE)
if (exists("OUTPUT_MODELS_LINEAR_DIR", inherits = TRUE)) {
  dir.create(path.expand(OUTPUT_MODELS_LINEAR_DIR), recursive = TRUE, showWarnings = FALSE)
}
if (exists("OUTPUT_MODELS_NN_DIR", inherits = TRUE)) {
  dir.create(path.expand(OUTPUT_MODELS_NN_DIR), recursive = TRUE, showWarnings = FALSE)
}
if (exists("OUTPUT_FIGURES_DIR", inherits = TRUE)) {
  dir.create(path.expand(OUTPUT_FIGURES_DIR), recursive = TRUE, showWarnings = FALSE)
}

cat(sprintf("\nBase config: %s\n", base_config_path))
cat(sprintf("Bin overlay config: %s\n", bin_config_path))
cat(sprintf("ATAC bin label: %s\n", ATAC_BIN_LABEL))
cat(sprintf("Bin metacell dir: %s\n", ATAC_BIN_METACELL_OUTPUT_DIR))
cat(sprintf("Bin feature dir: %s\n", ATAC_BIN_FEATURES_OUTPUT_DIR))
if (exists("OUTPUT_MODELS_LINEAR_DIR", inherits = TRUE)) {
  cat(sprintf("Bin linear model dir: %s\n", OUTPUT_MODELS_LINEAR_DIR))
}
if (exists("OUTPUT_MODELS_NN_DIR", inherits = TRUE)) {
  cat(sprintf("Bin neural network dir: %s\n", OUTPUT_MODELS_NN_DIR))
}

if (!is.null(specific_steps)) {
  steps_to_run <- specific_steps
} else {
  steps_to_run <- seq(start_step, stop_step)
}
cat(sprintf("\nSteps to execute: %s\n", paste(steps_to_run, collapse = ", ")))

step_info <- list(
  list(name = "Quality Control", script = "R/01_quality_control.R"),
  list(name = "Data Splitting + Target Gene Resolution", script = "R/02_data_splitting.R"),
  list(name = "Metacell Creation (pca_lsi bins)", script = "R/03_metacell_creation_pca_lsi_bins.R"),
  list(name = "Feature Extraction (ATAC bins + HVGs)", script = "R/04_feature_extraction_bins.R"),
  list(name = "Linear and Tree-Based Model Training", script = "R/05_linear_tree_models.R"),
  list(name = "Neural Network Training", script = "R/06_neural_network.R")
)

start_time <- Sys.time()
step_times <- list()

for (step_num in steps_to_run) {
  if (step_num < 1 || step_num > length(step_info)) {
    warning(sprintf("Invalid step number: %d. Skipping.", step_num))
    next
  }

  step <- step_info[[step_num]]

  cat("\n")
  cat("------------------------------------------------------------\n")
  cat(sprintf("  STEP %d: %s\n", step_num, step$name))
  cat("------------------------------------------------------------\n")

  step_start <- Sys.time()

  if (!file.exists(step$script)) {
    warning(sprintf("Script not found: %s", step$script))
    next
  }

  tryCatch({
    source(step$script, local = new.env())
    step_times[[step_num]] <- difftime(Sys.time(), step_start, units = "mins")
    cat(sprintf("\n[SUCCESS] Step %d completed in %.1f minutes\n",
                step_num, as.numeric(step_times[[step_num]])))
  }, error = function(e) {
    cat(sprintf("\n[ERROR] Step %d failed: %s\n", step_num, e$message))
    cat("\nPipeline terminated due to error.\n")
    quit(status = 1)
  })
}

end_time <- Sys.time()
total_time <- difftime(end_time, start_time, units = "mins")

cat("\n")
cat("============================================================\n")
cat("               COMBINED BIN PIPELINE COMPLETE               \n")
cat("============================================================\n")
cat("\n")
cat("Execution Time Summary:\n")
for (step_num in names(step_times)) {
  step <- step_info[[as.integer(step_num)]]
  cat(sprintf("  Step %s (%s): %.1f minutes\n",
              step_num, step$name, as.numeric(step_times[[step_num]])))
}
cat(sprintf("\nTotal execution time: %.1f minutes (%.1f hours)\n",
            as.numeric(total_time), as.numeric(total_time) / 60))

cat("\nOutput Locations:\n")
cat(sprintf("  Seurat objects:  %s\n", OUTPUT_SEURAT_DIR))
cat(sprintf("  Data splits:     %s\n", OUTPUT_SPLITS_DIR))
cat(sprintf("  Bin metacells:   %s\n", ATAC_BIN_METACELL_OUTPUT_DIR))
cat(sprintf("  Bin features:    %s\n", ATAC_BIN_FEATURES_OUTPUT_DIR))
if (exists("OUTPUT_MODELS_LINEAR_DIR", inherits = TRUE)) {
  cat(sprintf("  Model results:   %s\n", OUTPUT_MODELS_LINEAR_DIR))
}
cat("\n")
