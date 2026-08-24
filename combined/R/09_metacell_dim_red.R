#!/usr/bin/env Rscript
# ============================================================================
# Step_090: Reconstruct Test Metacell Matrices and Run Dimensionality Reduction
# ============================================================================
#
# Rebuilds real and predicted gene x test-cell matrices from existing combined
# model outputs, then makes Step_145-style Seurat UMAP plots for real vs
# predicted expression.
#
# Expected current-repo inputs:
#   - OUTPUT_METACELLS_DIR/smoothed_test.rds
#   - OUTPUT_MODELS_LINEAR_DIR/<gene_set>/<gene>/predictions_test.csv
#     or OUTPUT_MODELS_NN_DIR/<gene_set>/<gene>/predictions_test.csv
#
# This script is intentionally post hoc: it does not retrain models and does
# not require the pipeline to be rerun.
# ============================================================================

start_time <- Sys.time()

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = FALSE)))
  }
  "."
}

print_usage <- function() {
  cat("
Metacell Matrix Reconstruction and Dimensionality Reduction

Usage:
  Rscript 09_metacell_dim_red.R [options]

Options:
  --config PATH         Dataset config.R. Defaults to SCMULTIPREDICT_CONFIG.
  --backend BACKEND     deepnn, random_forest, rf, nn. Defaults to deepnn.
  --gene-set SET        HVG, Random_genes, or both. Defaults from MODEL_GENE_SET.
  --model-column COL    Prediction column in predictions_test.csv.
                        Defaults to DeepNN or RandomForest from backend.
  --feature-arm LABEL   Feature arm label. Defaults from ATAC_FEATURE_APPROACH_LABEL.
  --model-dir PATH      Override model output directory containing gene-set folders.
  --metacell-dir PATH   Override metacell directory containing smoothed_test.rds.
  --output-dir PATH     Override output directory.
  --genes G1,G2         Optional comma-separated gene subset.
  --gene-file PATH      Optional one-gene-per-line subset.
  --variable-features N Number of variable genes for PCA/UMAP. Default: 100.
  --umap-dims N         Maximum PCA dimensions for UMAP. Default: 5.
  --resolution X        Seurat clustering resolution. Default: 0.5.
  --min-cells N         CreateSeuratObject min.cells. Default: 0.
  --min-features N      CreateSeuratObject min.features. Default: 0.
  --matrix-only         Reconstruct/save matrices and skip Seurat plots.
  --help                Show this help.

Examples:
  Rscript combined/R/09_metacell_dim_red.R --config /path/config.R --backend deepnn --gene-set HVG
  Rscript combined/R/09_metacell_dim_red.R --config /path/config.R --backend rf --model-column RandomForest
")
}

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

need_value <- function(args, i, option) {
  if (i >= length(args)) {
    stop("Missing value after ", option)
  }
  args[[i + 1L]]
}

parse_cli <- function(args) {
  opts <- list(
    config = NULL,
    backend = NULL,
    gene_set = NULL,
    model_column = NULL,
    feature_arm = NULL,
    model_dir = NULL,
    metacell_dir = NULL,
    output_dir = NULL,
    genes = NULL,
    gene_file = NULL,
    variable_features = 100L,
    umap_dims = 5L,
    resolution = 0.5,
    min_cells = 0L,
    min_features = 0L,
    matrix_only = FALSE,
    help = FALSE
  )
  positional <- character(0)

  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (arg %in% c("--help", "-h")) {
      opts$help <- TRUE
      i <- i + 1L
    } else if (arg %in% c("--config", "-c")) {
      opts$config <- need_value(args, i, arg)
      i <- i + 2L
    } else if (arg %in% c("--backend", "--model", "-b")) {
      opts$backend <- need_value(args, i, arg)
      i <- i + 2L
    } else if (arg %in% c("--gene-set", "--geneset", "-s")) {
      opts$gene_set <- need_value(args, i, arg)
      i <- i + 2L
    } else if (arg == "--model-column") {
      opts$model_column <- need_value(args, i, arg)
      i <- i + 2L
    } else if (arg == "--feature-arm") {
      opts$feature_arm <- need_value(args, i, arg)
      i <- i + 2L
    } else if (arg == "--model-dir") {
      opts$model_dir <- need_value(args, i, arg)
      i <- i + 2L
    } else if (arg == "--metacell-dir") {
      opts$metacell_dir <- need_value(args, i, arg)
      i <- i + 2L
    } else if (arg == "--output-dir") {
      opts$output_dir <- need_value(args, i, arg)
      i <- i + 2L
    } else if (arg == "--genes") {
      opts$genes <- need_value(args, i, arg)
      i <- i + 2L
    } else if (arg == "--gene-file") {
      opts$gene_file <- need_value(args, i, arg)
      i <- i + 2L
    } else if (arg == "--variable-features") {
      opts$variable_features <- as.integer(need_value(args, i, arg))
      i <- i + 2L
    } else if (arg == "--umap-dims") {
      opts$umap_dims <- as.integer(need_value(args, i, arg))
      i <- i + 2L
    } else if (arg == "--resolution") {
      opts$resolution <- as.numeric(need_value(args, i, arg))
      i <- i + 2L
    } else if (arg == "--min-cells") {
      opts$min_cells <- as.integer(need_value(args, i, arg))
      i <- i + 2L
    } else if (arg == "--min-features") {
      opts$min_features <- as.integer(need_value(args, i, arg))
      i <- i + 2L
    } else if (arg == "--matrix-only") {
      opts$matrix_only <- TRUE
      i <- i + 1L
    } else {
      positional <- c(positional, arg)
      i <- i + 1L
    }
  }

  if (is.null(opts$gene_set) && length(positional) >= 1L) opts$gene_set <- positional[[1L]]
  if (is.null(opts$backend) && length(positional) >= 2L) opts$backend <- positional[[2L]]
  opts
}

normalize_backend <- function(backend) {
  backend <- tolower(trimws(as.character(backend[[1L]])))
  if (backend %in% c("rf", "randomforest", "random_forest", "random-forest")) {
    return("random_forest")
  }
  if (backend %in% c("nn", "deepnn", "deep_nn", "neural_network", "neural-network", "keras")) {
    return("deepnn")
  }
  stop("Unknown backend: ", backend, ". Use deepnn or random_forest.")
}

backend_label <- function(backend) {
  switch(
    backend,
    random_forest = "RandomForest",
    deepnn = "DeepNN",
    backend
  )
}

default_model_column <- function(backend) {
  backend_label(backend)
}

number_to_word <- function(n) {
  words <- c("One", "Two", "Three", "Four", "Five", "Six", "Seven", "Eight", "Nine", "Ten")
  if (!is.na(n) && n >= 1 && n <= length(words)) {
    words[[n]]
  } else {
    as.character(n)
  }
}

config_value <- function(name, default = NULL) {
  if (exists(name, inherits = TRUE)) {
    return(get(name, inherits = TRUE))
  }
  default
}

resolve_config_path <- function(config_arg, script_dir) {
  if (!is.null(config_arg) && nzchar(config_arg)) {
    return(normalizePath(path.expand(config_arg), mustWork = TRUE))
  }

  env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
  if (nzchar(env_config)) {
    return(normalizePath(path.expand(env_config), mustWork = TRUE))
  }

  candidates <- c(
    file.path(script_dir, "config.R"),
    file.path(script_dir, "config_template.R"),
    "config.R",
    "config_template.R"
  )
  for (candidate in candidates) {
    if (file.exists(candidate)) {
      return(normalizePath(candidate, mustWork = TRUE))
    }
  }

  stop("No config found. Pass --config /path/to/config.R or set SCMULTIPREDICT_CONFIG.")
}

normalize_gene_set_name <- function(gene_set_name) {
  gene_set_name <- trimws(as.character(gene_set_name[[1L]]))
  lower <- tolower(gene_set_name)
  if (lower %in% c("hvg", "hvgs")) return("HVG")
  if (lower %in% c("random", "random_genes", "random-genes", "randomgenes")) return("Random_genes")
  if (lower == "both") return("both")
  gene_set_name
}

gene_sets_from_config <- function(gene_set_arg) {
  if (!is.null(gene_set_arg) && nzchar(gene_set_arg)) {
    gene_set_arg <- normalize_gene_set_name(gene_set_arg)
    if (identical(gene_set_arg, "both")) {
      return(c("HVG", "Random_genes"))
    }
    return(gene_set_arg)
  }

  model_gene_set <- normalize_gene_set_name(config_value("MODEL_GENE_SET", "HVG"))
  if (identical(model_gene_set, "both")) {
    c("HVG", "Random_genes")
  } else {
    model_gene_set
  }
}

split_csv_arg <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  genes <- unlist(strsplit(x, ",", fixed = TRUE), use.names = FALSE)
  genes <- trimws(genes)
  genes[nzchar(genes)]
}

read_gene_file <- function(path) {
  if (is.null(path) || !nzchar(path)) return(character(0))
  path <- path.expand(path)
  if (!file.exists(path)) stop("Gene file not found: ", path)
  genes <- readLines(path, warn = FALSE)
  genes <- sub("#.*$", "", genes)
  genes <- trimws(genes)
  genes[nzchar(genes)]
}

resolve_nn_output_dir <- function(model_dir, arch_label, feature_arm = NULL) {
  model_dir <- path.expand(model_dir)
  feature_arm <- if (is.null(feature_arm)) "" else trimws(as.character(feature_arm[[1L]]))
  leaf <- basename(model_dir)

  if (!nzchar(feature_arm)) {
    if (identical(leaf, arch_label)) return(model_dir)
    return(file.path(model_dir, arch_label))
  }

  is_feature_arm <- identical(leaf, feature_arm) ||
    identical(leaf, "peak_approach") ||
    grepl("^bins_[0-9]+bp_", leaf) ||
    identical(leaf, "peak_consensus")

  if (is_feature_arm) {
    parent_dir <- dirname(model_dir)
    if (identical(basename(parent_dir), arch_label)) {
      return(file.path(parent_dir, feature_arm))
    }
    return(file.path(parent_dir, arch_label, feature_arm))
  }

  if (identical(leaf, arch_label)) {
    return(file.path(model_dir, feature_arm))
  }

  file.path(model_dir, arch_label, feature_arm)
}

resolve_linear_output_dir <- function(model_dir, feature_arm = NULL) {
  model_dir <- path.expand(model_dir)
  feature_arm <- if (is.null(feature_arm)) "" else trimws(as.character(feature_arm[[1L]]))

  if (!nzchar(feature_arm) || identical(feature_arm, "peak_approach")) {
    return(model_dir)
  }
  if (identical(basename(model_dir), feature_arm)) {
    return(model_dir)
  }

  leaf <- basename(model_dir)
  is_feature_arm <- identical(leaf, "peak_approach") ||
    identical(leaf, "peak_consensus") ||
    grepl("^bins_[0-9]+bp_", leaf)

  if (is_feature_arm) {
    return(file.path(dirname(model_dir), feature_arm))
  }

  candidate <- file.path(model_dir, feature_arm)
  if (dir.exists(candidate)) {
    return(candidate)
  }

  model_dir
}

resolve_model_dir <- function(backend, model_dir_override, feature_arm) {
  if (!is.null(model_dir_override) && nzchar(model_dir_override)) {
    return(path.expand(model_dir_override))
  }

  if (identical(backend, "random_forest")) {
    if (!exists("OUTPUT_MODELS_LINEAR_DIR", inherits = TRUE)) {
      stop("OUTPUT_MODELS_LINEAR_DIR is missing from the config. Pass --model-dir explicitly.")
    }
    return(resolve_linear_output_dir(OUTPUT_MODELS_LINEAR_DIR, feature_arm))
  }

  if (!exists("OUTPUT_MODELS_NN_DIR", inherits = TRUE)) {
    stop("OUTPUT_MODELS_NN_DIR is missing from the config. Pass --model-dir explicitly.")
  }

  arch_label <- as.character(config_value(
    "NN_ARCH_LABEL",
    paste0(number_to_word(as.integer(config_value("NN_N_HIDDEN_LAYERS", 3L))), "_hidden_layer")
  )[[1L]])
  resolve_nn_output_dir(OUTPUT_MODELS_NN_DIR, arch_label, feature_arm)
}

resolve_metacell_dir <- function(metacell_dir_override) {
  if (!is.null(metacell_dir_override) && nzchar(metacell_dir_override)) {
    return(path.expand(metacell_dir_override))
  }
  if (exists("ATAC_BIN_METACELL_INPUT_DIR", inherits = TRUE)) {
    return(path.expand(ATAC_BIN_METACELL_INPUT_DIR))
  }
  if (exists("ATAC_BIN_METACELL_OUTPUT_DIR", inherits = TRUE)) {
    return(path.expand(ATAC_BIN_METACELL_OUTPUT_DIR))
  }
  if (exists("OUTPUT_METACELLS_DIR", inherits = TRUE)) {
    return(path.expand(OUTPUT_METACELLS_DIR))
  }
  stop("No metacell directory found in config. Pass --metacell-dir explicitly.")
}

resolve_output_dir <- function(output_dir_override, backend_dir, gene_set_name, multi_gene_sets) {
  if (!is.null(output_dir_override) && nzchar(output_dir_override)) {
    base_dir <- path.expand(output_dir_override)
    if (multi_gene_sets) return(file.path(base_dir, gene_set_name))
    return(base_dir)
  }

  output_figures_dir <- config_value("OUTPUT_FIGURES_DIR", NULL)
  if (is.null(output_figures_dir)) {
    output_figures_dir <- file.path(
      path.expand(config_value("BASE_RESULTS_DIR", ".")),
      "figures",
      as.character(config_value("SAMPLE_NAME", "sample")[[1L]]),
      as.character(config_value("DIMRED_METHOD_SUFFIX", "method")[[1L]])
    )
  }

  file.path(path.expand(output_figures_dir), "metacell_dim_red", backend_dir, gene_set_name)
}

match_column <- function(df, desired, required = TRUE, role = "column") {
  if (desired %in% names(df)) return(desired)
  idx <- match(tolower(desired), tolower(names(df)))
  if (!is.na(idx)) return(names(df)[[idx]])
  if (required) stop("Required ", role, " not found: ", desired)
  NULL
}

safe_read_prediction <- function(path, model_column, cells) {
  if (!file.exists(path)) return(NULL)

  df <- tryCatch(
    utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)

  cell_col <- match_column(df, "Cell_ID", required = TRUE, role = "cell column")
  pred_col <- match_column(df, model_column, required = TRUE, role = "prediction column")
  actual_col <- match_column(df, "Actual", required = FALSE, role = "actual column")

  cell_ids <- as.character(df[[cell_col]])
  pred <- suppressWarnings(as.numeric(df[[pred_col]]))
  names(pred) <- cell_ids

  actual <- NULL
  if (!is.null(actual_col)) {
    actual <- suppressWarnings(as.numeric(df[[actual_col]]))
    names(actual) <- cell_ids
  }

  list(
    prediction = pred[cells],
    actual = if (!is.null(actual)) actual[cells] else NULL,
    n_rows = nrow(df),
    n_missing_cells = sum(!cells %in% cell_ids),
    model_column = pred_col,
    actual_column = actual_col
  )
}

matrix_row_from_source <- function(source_matrix, gene_name, cells) {
  if (is.null(source_matrix)) return(NULL)
  if (!gene_name %in% rownames(source_matrix)) return(NULL)
  values <- as.numeric(source_matrix[gene_name, cells, drop = TRUE])
  names(values) <- cells
  values
}

reconstruct_matrices <- function(gene_set_name, model_dir, metacell_dir, model_column,
                                 gene_filter, output_dir) {
  gene_set_dir <- file.path(model_dir, gene_set_name)
  if (!dir.exists(gene_set_dir)) {
    stop("Model gene-set directory not found: ", gene_set_dir)
  }

  smoothed_test_file <- file.path(metacell_dir, "smoothed_test.rds")
  if (!file.exists(smoothed_test_file)) {
    stop("smoothed_test.rds not found: ", smoothed_test_file)
  }

  smoothed_test <- readRDS(smoothed_test_file)
  real_source <- smoothed_test$rna_log1p %||% NULL
  cells <- smoothed_test$cells %||% colnames(real_source)
  cells <- as.character(cells)
  if (length(cells) == 0) {
    stop("Could not infer test cells from smoothed_test.rds.")
  }

  gene_dirs <- list.dirs(gene_set_dir, recursive = FALSE, full.names = TRUE)
  gene_dirs <- gene_dirs[file.exists(file.path(gene_dirs, "predictions_test.csv"))]
  genes <- basename(gene_dirs)

  if (length(gene_filter) > 0) {
    keep <- genes %in% gene_filter
    gene_dirs <- gene_dirs[keep]
    genes <- genes[keep]
  }

  if (length(genes) == 0) {
    stop("No prediction files found for gene set ", gene_set_name, " in: ", gene_set_dir)
  }

  pred_rows <- list()
  real_rows <- list()
  metadata_rows <- list()
  skipped <- list()

  for (idx in seq_along(genes)) {
    gene_name <- genes[[idx]]
    pred_file <- file.path(gene_dirs[[idx]], "predictions_test.csv")
    pred <- tryCatch(
      safe_read_prediction(pred_file, model_column, cells),
      error = function(e) {
        skipped[[gene_name]] <<- e$message
        NULL
      }
    )
    if (is.null(pred)) {
      skipped[[gene_name]] <- "Prediction file is missing or unreadable."
      next
    }

    real_values <- pred$actual
    real_source_used <- "predictions_test.csv:Actual"
    if (is.null(real_values) || all(is.na(real_values))) {
      real_values <- matrix_row_from_source(real_source, gene_name, cells)
      real_source_used <- "smoothed_test.rds:rna_log1p"
    }
    if (is.null(real_values) || all(is.na(real_values))) {
      skipped[[gene_name]] <- "No usable real-expression values found."
      next
    }

    pred_rows[[gene_name]] <- pred$prediction
    real_rows[[gene_name]] <- real_values
    metadata_rows[[gene_name]] <- data.frame(
      Gene = gene_name,
      GeneSet = gene_set_name,
      PredictionFile = pred_file,
      ModelColumn = pred$model_column,
      ActualColumn = pred$actual_column %||% "",
      RealExpressionSource = real_source_used,
      NPredictionRows = pred$n_rows,
      NMissingCellsInPredictionFile = pred$n_missing_cells,
      stringsAsFactors = FALSE
    )
  }

  if (length(pred_rows) == 0) {
    stop("No genes could be reconstructed for gene set ", gene_set_name, ".")
  }

  predicted_matrix <- do.call(rbind, pred_rows)
  real_matrix <- do.call(rbind, real_rows)
  colnames(predicted_matrix) <- cells
  colnames(real_matrix) <- cells

  complete_cells <- colSums(is.na(predicted_matrix) | is.na(real_matrix)) == 0
  dropped_cells <- colnames(predicted_matrix)[!complete_cells]
  predicted_matrix <- predicted_matrix[, complete_cells, drop = FALSE]
  real_matrix <- real_matrix[, complete_cells, drop = FALSE]

  if (ncol(predicted_matrix) < 3) {
    stop("Fewer than 3 complete test cells remain after reconstruction.")
  }
  if (nrow(predicted_matrix) < 2) {
    stop("Fewer than 2 reconstructed genes remain after filtering.")
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  saveRDS(real_matrix, file.path(output_dir, "real_expression_test_matrix.rds"))
  saveRDS(predicted_matrix, file.path(output_dir, "predicted_expression_test_matrix.rds"))

  reconstruction_metadata <- do.call(rbind, metadata_rows)
  utils::write.csv(
    reconstruction_metadata,
    file.path(output_dir, "reconstruction_metadata.csv"),
    row.names = FALSE
  )

  if (length(skipped) > 0) {
    skipped_df <- data.frame(
      Gene = names(skipped),
      Reason = unlist(skipped, use.names = FALSE),
      stringsAsFactors = FALSE
    )
    utils::write.csv(skipped_df, file.path(output_dir, "skipped_genes.csv"), row.names = FALSE)
  }

  summary_df <- data.frame(
    GeneSet = gene_set_name,
    ModelDir = model_dir,
    MetacellDir = metacell_dir,
    OutputDir = output_dir,
    NGenes = nrow(predicted_matrix),
    NCells = ncol(predicted_matrix),
    NDroppedCellsWithMissingValues = length(dropped_cells),
    NSkippedGenes = length(skipped),
    CreatedAt = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
  utils::write.csv(summary_df, file.path(output_dir, "reconstruction_summary.csv"), row.names = FALSE)

  list(
    real_matrix = real_matrix,
    predicted_matrix = predicted_matrix,
    metadata = reconstruction_metadata,
    summary = summary_df,
    dropped_cells = dropped_cells,
    skipped = skipped
  )
}

nonnegative_matrix <- function(mat, label) {
  mat <- as.matrix(mat)
  n_negative <- sum(mat < 0, na.rm = TRUE)
  if (n_negative > 0) {
    cat(sprintf("  WARNING: %s has %d negative values; clamping to zero for Seurat.\n",
                label, n_negative))
    mat[mat < 0] <- 0
  }
  mat[!is.finite(mat)] <- 0
  mat
}

as_sparse <- function(mat) {
  Matrix::Matrix(mat, sparse = TRUE)
}

set_rna_data_layer <- function(obj, mat) {
  mat <- as_sparse(mat)
  obj <- tryCatch(
    Seurat::SetAssayData(obj, assay = "RNA", layer = "data", new.data = mat),
    error = function(e) Seurat::SetAssayData(obj, assay = "RNA", slot = "data", new.data = mat)
  )
  obj
}

make_expression_object <- function(expr_matrix, project, min_cells, min_features) {
  expr_matrix <- nonnegative_matrix(expr_matrix, project)
  obj <- Seurat::CreateSeuratObject(
    counts = as_sparse(expr_matrix),
    project = project,
    min.cells = min_cells,
    min.features = min_features
  )
  obj <- set_rna_data_layer(obj, expr_matrix[rownames(obj), colnames(obj), drop = FALSE])
  obj
}

run_expression_dimred <- function(obj, variable_features_n, umap_dims, resolution) {
  if (ncol(obj) < 3) {
    stop("Need at least 3 cells for UMAP/clustering.")
  }
  if (nrow(obj) < 2) {
    stop("Need at least 2 genes for PCA/UMAP.")
  }

  nfeatures <- min(as.integer(variable_features_n), nrow(obj))
  obj <- Seurat::FindVariableFeatures(
    obj,
    selection.method = "vst",
    nfeatures = nfeatures,
    verbose = FALSE
  )

  var_features <- Seurat::VariableFeatures(obj)
  if (length(var_features) < 2) {
    var_features <- rownames(obj)
  }
  var_features <- head(var_features, nfeatures)

  obj <- Seurat::ScaleData(obj, features = rownames(obj), verbose = FALSE)

  npcs <- min(as.integer(umap_dims), length(var_features) - 1L, ncol(obj) - 1L)
  if (npcs < 2) {
    stop("Need at least 2 usable PCA dimensions for UMAP.")
  }

  obj <- Seurat::RunPCA(
    obj,
    features = var_features,
    npcs = npcs,
    verbose = FALSE
  )

  dims_to_use <- seq_len(npcs)
  n_neighbors <- min(30L, max(2L, ncol(obj) - 1L))
  obj <- Seurat::RunUMAP(
    obj,
    dims = dims_to_use,
    n.neighbors = n_neighbors,
    verbose = FALSE
  )

  obj <- Seurat::FindNeighbors(
    obj,
    reduction = "umap",
    dims = seq_len(2L),
    verbose = FALSE
  )
  obj <- Seurat::FindClusters(
    obj,
    resolution = resolution,
    verbose = FALSE
  )

  obj
}

save_plot_both <- function(plot, filename_base, width, height, units = "cm") {
  ggplot2::ggsave(
    paste0(filename_base, ".pdf"),
    plot = plot,
    width = width,
    height = height,
    units = units,
    device = "pdf"
  )
  ggplot2::ggsave(
    paste0(filename_base, ".png"),
    plot = plot,
    width = width,
    height = height,
    units = units,
    dpi = 300
  )
}

run_seurat_outputs <- function(reconstructed, output_dir, backend_dir, variable_features_n,
                               umap_dims, resolution, min_cells, min_features) {
  real_obj <- make_expression_object(
    reconstructed$real_matrix,
    project = "Real",
    min_cells = min_cells,
    min_features = min_features
  )
  predicted_obj <- make_expression_object(
    reconstructed$predicted_matrix,
    project = "Predicted",
    min_cells = min_cells,
    min_features = min_features
  )

  common_cells <- intersect(colnames(real_obj), colnames(predicted_obj))
  if (length(common_cells) < 3) {
    stop("Fewer than 3 cells are shared between real and predicted Seurat objects.")
  }
  real_obj <- real_obj[, common_cells]
  predicted_obj <- predicted_obj[, common_cells]

  real_obj <- run_expression_dimred(real_obj, variable_features_n, umap_dims, resolution)
  predicted_obj <- run_expression_dimred(predicted_obj, variable_features_n, umap_dims, resolution)

  real_clusters <- as.character(real_obj@meta.data$seurat_clusters)
  names(real_clusters) <- rownames(real_obj@meta.data)
  predicted_obj@meta.data$real_clusters <- real_clusters[rownames(predicted_obj@meta.data)]

  plot_real <- Seurat::DimPlot(
    real_obj,
    reduction = "umap",
    label = TRUE,
    label.size = 5
  ) +
    ggplot2::ggtitle("Real expression\nas input") +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))

  plot_predicted <- Seurat::DimPlot(
    predicted_obj,
    reduction = "umap",
    group.by = "real_clusters",
    label = TRUE,
    label.size = 5
  ) +
    ggplot2::ggtitle(paste0(backend_dir, " predicted expression\nas input")) +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))

  plot_combined <- plot_real + plot_predicted

  save_plot_both(
    plot_real,
    file.path(output_dir, "UMAP.Test_Metacells.Real_expression"),
    width = 12,
    height = 10
  )
  save_plot_both(
    plot_predicted,
    file.path(output_dir, "UMAP.Test_Metacells.Predicted_expression"),
    width = 12,
    height = 10
  )
  save_plot_both(
    plot_combined,
    file.path(output_dir, "UMAP.Test_Metacells.Real_vs_Predicted"),
    width = 22,
    height = 10
  )

  saveRDS(real_obj, file.path(output_dir, "seurat_object.real.rds"))
  saveRDS(predicted_obj, file.path(output_dir, "seurat_object.predicted.rds"))
  saveRDS(real_obj@meta.data, file.path(output_dir, "df.seurat_metadata.real.rds"))
  saveRDS(predicted_obj@meta.data, file.path(output_dir, "df.seurat_metadata.predicted.rds"))

  invisible(list(real = real_obj, predicted = predicted_obj))
}

opts <- parse_cli(commandArgs(trailingOnly = TRUE))
if (isTRUE(opts$help)) {
  print_usage()
  quit(status = 0)
}

script_dir <- get_script_dir()
config_path <- resolve_config_path(opts$config, script_dir)
cat("Loading configuration from:", config_path, "\n")
source(config_path)

backend <- normalize_backend(opts$backend %||% config_value("METACELL_DIM_RED_BACKEND", "deepnn"))
backend_dir <- backend_label(backend)
model_column <- opts$model_column %||% default_model_column(backend)
feature_arm <- opts$feature_arm %||% as.character(config_value("ATAC_FEATURE_APPROACH_LABEL", "peak_approach")[[1L]])
gene_sets_to_process <- gene_sets_from_config(opts$gene_set)
gene_filter <- unique(c(split_csv_arg(opts$genes), read_gene_file(opts$gene_file)))
metacell_dir <- resolve_metacell_dir(opts$metacell_dir)
model_dir <- resolve_model_dir(backend, opts$model_dir, feature_arm)

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 090: Test Metacell Matrix Reconstruction + Dimensionality Reduction\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat("Configuration:\n")
cat(sprintf("  Sample: %s\n", as.character(config_value("SAMPLE_NAME", "unknown")[[1L]])))
cat(sprintf("  Backend: %s\n", backend_dir))
cat(sprintf("  Model column: %s\n", model_column))
cat(sprintf("  Gene sets: %s\n", paste(gene_sets_to_process, collapse = ", ")))
cat(sprintf("  Feature arm: %s\n", feature_arm))
cat(sprintf("  Metacell dir: %s\n", metacell_dir))
cat(sprintf("  Model dir: %s\n", model_dir))
if (length(gene_filter) > 0) {
  cat(sprintf("  Gene subset: %d genes\n", length(gene_filter)))
}
cat(sprintf("  Matrix only: %s\n", if (isTRUE(opts$matrix_only)) "yes" else "no"))
cat("\n")

if (!isTRUE(opts$matrix_only)) {
  suppressPackageStartupMessages({
    library(Matrix)
    library(Seurat)
    library(ggplot2)
    library(patchwork)
  })
} else {
  suppressPackageStartupMessages(library(Matrix))
}

for (gene_set_name in gene_sets_to_process) {
  cat("\n", paste(rep("=", 70), collapse = ""), "\n")
  cat(sprintf(">>> Processing Gene Set: %s <<<\n", gene_set_name))
  cat(paste(rep("=", 70), collapse = ""), "\n")

  output_dir <- resolve_output_dir(
    opts$output_dir,
    backend_dir,
    gene_set_name,
    multi_gene_sets = length(gene_sets_to_process) > 1L
  )
  cat(sprintf("Output dir: %s\n", output_dir))

  reconstructed <- reconstruct_matrices(
    gene_set_name = gene_set_name,
    model_dir = model_dir,
    metacell_dir = metacell_dir,
    model_column = model_column,
    gene_filter = gene_filter,
    output_dir = output_dir
  )

  cat(sprintf("  Reconstructed matrix: %d genes x %d cells\n",
              nrow(reconstructed$predicted_matrix), ncol(reconstructed$predicted_matrix)))
  cat(sprintf("  Skipped genes: %d\n", length(reconstructed$skipped)))
  cat(sprintf("  Dropped cells with missing values: %d\n", length(reconstructed$dropped_cells)))

  if (!isTRUE(opts$matrix_only)) {
    run_seurat_outputs(
      reconstructed = reconstructed,
      output_dir = output_dir,
      backend_dir = backend_dir,
      variable_features_n = opts$variable_features,
      umap_dims = opts$umap_dims,
      resolution = opts$resolution,
      min_cells = opts$min_cells,
      min_features = opts$min_features
    )
    cat("  Saved Seurat objects and UMAP plots.\n")
  }
}

elapsed <- difftime(Sys.time(), start_time, units = "mins")
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("Metacell reconstruction step complete\n")
cat("=", rep("=", 70), "\n", sep = "")
cat(sprintf("Elapsed time: %.2f minutes\n", as.numeric(elapsed)))
