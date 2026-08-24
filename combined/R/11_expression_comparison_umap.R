#!/usr/bin/env Rscript
# ============================================================================
# Step_110: Real vs Predicted Expression Comparison on UMAP
# ============================================================================
#
# Consumes the Seurat objects created by 09_metacell_dim_red.R and creates
# paired real-vs-predicted FeaturePlot and VlnPlot outputs for each selected
# predicted gene.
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
Expression Comparison UMAP Plots

Usage:
  Rscript 11_expression_comparison_umap.R [options]

Options:
  --config PATH          Dataset config.R. Defaults to SCMULTIPREDICT_CONFIG.
  --backend BACKEND      deepnn, random_forest, rf, nn. Defaults to deepnn.
  --gene-set SET         HVG, Random_genes, or both. Defaults from MODEL_GENE_SET.
  --input-dir PATH       Step 09 output directory. Defaults from config/backend/gene set.
  --output-dir PATH      Output directory. Defaults to INPUT_DIR/expression_comparison_umap.
  --genes G1,G2          Optional comma-separated gene subset.
  --gene-file PATH       Optional one-gene-per-line subset.
  --max-genes N          Optional cap after filtering, useful for smoke tests.
  --real-slot SLOT       FeaturePlot slot for real object. Default: scale.data.
  --predicted-slot SLOT  FeaturePlot slot for predicted object. Default: counts.
  --help                 Show this help.

Examples:
  Rscript combined/R/11_expression_comparison_umap.R --config /path/config.R --backend deepnn --gene-set HVG
  Rscript combined/R/11_expression_comparison_umap.R --input-dir /path/to/metacell_dim_red/DeepNN/HVG --genes SUB1,ACTR2
")
}

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

need_value <- function(args, i, option) {
  if (i >= length(args)) stop("Missing value after ", option)
  args[[i + 1L]]
}

parse_cli <- function(args) {
  opts <- list(
    config = NULL,
    backend = NULL,
    gene_set = NULL,
    input_dir = NULL,
    output_dir = NULL,
    genes = NULL,
    gene_file = NULL,
    max_genes = NULL,
    real_slot = "scale.data",
    predicted_slot = "counts",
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
    } else if (arg == "--input-dir") {
      opts$input_dir <- need_value(args, i, arg)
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
    } else if (arg == "--max-genes") {
      opts$max_genes <- as.integer(need_value(args, i, arg))
      i <- i + 2L
    } else if (arg == "--real-slot") {
      opts$real_slot <- need_value(args, i, arg)
      i <- i + 2L
    } else if (arg == "--predicted-slot") {
      opts$predicted_slot <- need_value(args, i, arg)
      i <- i + 2L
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

config_value <- function(name, default = NULL) {
  if (exists(name, inherits = TRUE)) return(get(name, inherits = TRUE))
  default
}

resolve_config_path <- function(config_arg, script_dir, input_dir_arg) {
  if (!is.null(config_arg) && nzchar(config_arg)) {
    return(normalizePath(path.expand(config_arg), mustWork = TRUE))
  }

  env_config <- Sys.getenv("SCMULTIPREDICT_CONFIG", unset = "")
  if (nzchar(env_config)) {
    return(normalizePath(path.expand(env_config), mustWork = TRUE))
  }

  if (!is.null(input_dir_arg) && nzchar(input_dir_arg)) {
    return(NULL)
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

  stop("No config found. Pass --config /path/to/config.R, set SCMULTIPREDICT_CONFIG, or pass --input-dir.")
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
    if (identical(gene_set_arg, "both")) return(c("HVG", "Random_genes"))
    return(gene_set_arg)
  }

  model_gene_set <- normalize_gene_set_name(config_value("MODEL_GENE_SET", "HVG"))
  if (identical(model_gene_set, "both")) c("HVG", "Random_genes") else model_gene_set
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

resolve_step09_input_dir <- function(input_dir_arg, backend_dir, gene_set_name, multi_gene_sets) {
  if (!is.null(input_dir_arg) && nzchar(input_dir_arg)) {
    base_dir <- path.expand(input_dir_arg)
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

resolve_output_dir <- function(output_dir_arg, input_dir, gene_set_name, multi_gene_sets) {
  if (!is.null(output_dir_arg) && nzchar(output_dir_arg)) {
    base_dir <- path.expand(output_dir_arg)
    if (multi_gene_sets) return(file.path(base_dir, gene_set_name))
    return(base_dir)
  }
  file.path(input_dir, "expression_comparison_umap")
}

safe_filename <- function(x) {
  gsub("[^A-Za-z0-9_.-]+", "_", x)
}

available_layer_or_slot <- function(seurat_object, assay = "RNA", requested = "data") {
  if (!assay %in% names(seurat_object@assays)) {
    stop("Assay not found: ", assay)
  }

  assay_obj <- seurat_object[[assay]]
  layers <- tryCatch(SeuratObject::Layers(assay_obj), error = function(e) character(0))
  if (requested %in% layers) return(requested)

  fallback_order <- unique(c("data", "counts", "scale.data", layers))
  for (candidate in fallback_order) {
    if (candidate %in% layers) return(candidate)
  }

  requested
}

feature_plot <- function(seurat_object, gene, plot_slot, title, min_cutoff = NULL) {
  args <- list(
    object = seurat_object,
    features = gene,
    reduction = "umap",
    slot = plot_slot
  )
  if (!is.null(min_cutoff)) args$min.cutoff <- min_cutoff
  do.call(Seurat::FeaturePlot, args) + ggplot2::ggtitle(title)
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

combine_plots <- function(plot_a, plot_b) {
  if (requireNamespace("patchwork", quietly = TRUE)) {
    return(plot_a + plot_b)
  }
  if (requireNamespace("gridExtra", quietly = TRUE)) {
    return(gridExtra::arrangeGrob(plot_a, plot_b, ncol = 2))
  }
  stop("Need either patchwork or gridExtra to combine plots.")
}

select_genes <- function(real_object, predicted_object, gene_filter, max_genes) {
  genes <- intersect(rownames(real_object), rownames(predicted_object))
  genes <- sort(genes)

  if (length(gene_filter) > 0) {
    missing <- setdiff(gene_filter, genes)
    if (length(missing) > 0) {
      warning(sprintf("Skipping %d requested genes missing from Step 09 Seurat objects: %s",
                      length(missing), paste(head(missing, 10), collapse = ", ")))
    }
    genes <- gene_filter[gene_filter %in% genes]
  }

  if (!is.null(max_genes) && !is.na(max_genes) && max_genes > 0L) {
    genes <- head(genes, max_genes)
  }

  if (length(genes) == 0) {
    stop("No genes selected for plotting.")
  }

  genes
}

process_gene_set <- function(input_dir, output_dir, gene_set_name, backend_dir,
                             gene_filter, max_genes, real_slot, predicted_slot) {
  real_file <- file.path(input_dir, "seurat_object.real.rds")
  predicted_file <- file.path(input_dir, "seurat_object.predicted.rds")

  if (!file.exists(real_file)) {
    stop("Missing Step 09 real Seurat object: ", real_file)
  }
  if (!file.exists(predicted_file)) {
    stop("Missing Step 09 predicted Seurat object: ", predicted_file)
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  real_object <- readRDS(real_file)
  predicted_object <- readRDS(predicted_file)

  if (!"umap" %in% names(real_object@reductions)) {
    stop("Real Seurat object has no UMAP reduction. Run 09_metacell_dim_red.R first.")
  }
  if (!"umap" %in% names(predicted_object@reductions)) {
    stop("Predicted Seurat object has no UMAP reduction. Run 09_metacell_dim_red.R first.")
  }
  if (!"real_clusters" %in% colnames(predicted_object@meta.data)) {
    stop("Predicted Seurat object is missing real_clusters metadata from Step 09.")
  }

  DefaultAssay(real_object) <- "RNA"
  DefaultAssay(predicted_object) <- "RNA"

  real_plot_slot <- available_layer_or_slot(real_object, requested = real_slot)
  predicted_plot_slot <- available_layer_or_slot(predicted_object, requested = predicted_slot)
  genes <- select_genes(real_object, predicted_object, gene_filter, max_genes)

  feature_dir <- file.path(output_dir, "FeaturePlots")
  violin_dir <- file.path(output_dir, "VlnPlots")
  dir.create(feature_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(violin_dir, recursive = TRUE, showWarnings = FALSE)

  plot_manifest <- data.frame(
    Gene = genes,
    GeneSet = gene_set_name,
    Backend = backend_dir,
    FeaturePlotPDF = file.path(feature_dir, paste0("FeaturePlot.Test_Metacells.Real_vs_Predicted.", safe_filename(genes), ".pdf")),
    FeaturePlotPNG = file.path(feature_dir, paste0("FeaturePlot.Test_Metacells.Real_vs_Predicted.", safe_filename(genes), ".png")),
    VlnPlotPDF = file.path(violin_dir, paste0("VlnPlot.Test_Metacells.Real_vs_Predicted.", safe_filename(genes), ".pdf")),
    VlnPlotPNG = file.path(violin_dir, paste0("VlnPlot.Test_Metacells.Real_vs_Predicted.", safe_filename(genes), ".png")),
    stringsAsFactors = FALSE
  )

  predicted_expression_label <- paste0(backend_dir, " predicted expression")

  for (idx in seq_along(genes)) {
    gene <- genes[[idx]]
    cat(sprintf("  [%d/%d] %s\n", idx, length(genes), gene))

    real_feature <- feature_plot(
      real_object,
      gene = gene,
      plot_slot = real_plot_slot,
      title = paste0(gene, " - Real expression as input")
    )
    predicted_feature <- feature_plot(
      predicted_object,
      gene = gene,
      plot_slot = predicted_plot_slot,
      title = paste0(gene, " - ", predicted_expression_label, " as input"),
      min_cutoff = if (identical(predicted_plot_slot, "counts")) -2 else NULL
    )
    combined_feature <- combine_plots(real_feature, predicted_feature)
    save_plot_both(
      combined_feature,
      file.path(feature_dir, paste0("FeaturePlot.Test_Metacells.Real_vs_Predicted.", safe_filename(gene))),
      width = 20,
      height = 9
    )

    real_violin <- Seurat::VlnPlot(
      real_object,
      features = gene,
      pt.size = 0
    ) +
      ggplot2::geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
      ggplot2::ggtitle(paste0(gene, " - Real expression as input"))

    predicted_violin <- Seurat::VlnPlot(
      predicted_object,
      features = gene,
      pt.size = 0,
      group.by = "real_clusters"
    ) +
      ggplot2::geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
      ggplot2::ggtitle(paste0(gene, " - ", predicted_expression_label, " as input"))

    combined_violin <- combine_plots(real_violin, predicted_violin)
    save_plot_both(
      combined_violin,
      file.path(violin_dir, paste0("VlnPlot.Test_Metacells.Real_vs_Predicted.", safe_filename(gene))),
      width = 20,
      height = 9
    )
  }

  utils::write.csv(plot_manifest, file.path(output_dir, "expression_comparison_manifest.csv"), row.names = FALSE)

  summary_df <- data.frame(
    GeneSet = gene_set_name,
    Backend = backend_dir,
    InputDir = input_dir,
    OutputDir = output_dir,
    NGenesPlotted = length(genes),
    RealFeaturePlotSlot = real_plot_slot,
    PredictedFeaturePlotSlot = predicted_plot_slot,
    CreatedAt = as.character(Sys.time()),
    stringsAsFactors = FALSE
  )
  utils::write.csv(summary_df, file.path(output_dir, "expression_comparison_summary.csv"), row.names = FALSE)

  list(summary = summary_df, manifest = plot_manifest)
}

opts <- parse_cli(commandArgs(trailingOnly = TRUE))
if (isTRUE(opts$help)) {
  print_usage()
  quit(status = 0)
}

script_dir <- get_script_dir()
config_path <- resolve_config_path(opts$config, script_dir, opts$input_dir)
if (!is.null(config_path)) {
  cat("Loading configuration from:", config_path, "\n")
  source(config_path)
}

backend <- normalize_backend(opts$backend %||% config_value("METACELL_DIM_RED_BACKEND", "deepnn"))
backend_dir <- backend_label(backend)
gene_sets_to_process <- gene_sets_from_config(opts$gene_set)
gene_filter <- unique(c(split_csv_arg(opts$genes), read_gene_file(opts$gene_file)))

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 110: Real vs Predicted Expression Comparison UMAP\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat("Configuration:\n")
cat(sprintf("  Sample: %s\n", as.character(config_value("SAMPLE_NAME", "unknown")[[1L]])))
cat(sprintf("  Backend: %s\n", backend_dir))
cat(sprintf("  Gene sets: %s\n", paste(gene_sets_to_process, collapse = ", ")))
if (length(gene_filter) > 0) {
  cat(sprintf("  Gene subset: %d genes\n", length(gene_filter)))
}
if (!is.null(opts$max_genes) && !is.na(opts$max_genes)) {
  cat(sprintf("  Max genes: %d\n", opts$max_genes))
}
cat("\n")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

for (gene_set_name in gene_sets_to_process) {
  input_dir <- resolve_step09_input_dir(
    opts$input_dir,
    backend_dir,
    gene_set_name,
    multi_gene_sets = length(gene_sets_to_process) > 1L
  )
  output_dir <- resolve_output_dir(
    opts$output_dir,
    input_dir,
    gene_set_name,
    multi_gene_sets = length(gene_sets_to_process) > 1L
  )

  cat("\n", paste(rep("=", 70), collapse = ""), "\n")
  cat(sprintf(">>> Processing Gene Set: %s <<<\n", gene_set_name))
  cat(paste(rep("=", 70), collapse = ""), "\n")
  cat(sprintf("Input dir:  %s\n", input_dir))
  cat(sprintf("Output dir: %s\n", output_dir))

  result <- process_gene_set(
    input_dir = input_dir,
    output_dir = output_dir,
    gene_set_name = gene_set_name,
    backend_dir = backend_dir,
    gene_filter = gene_filter,
    max_genes = opts$max_genes,
    real_slot = opts$real_slot,
    predicted_slot = opts$predicted_slot
  )

  cat(sprintf("  Plotted genes: %d\n", result$summary$NGenesPlotted[[1L]]))
}

elapsed <- difftime(Sys.time(), start_time, units = "mins")
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("Expression comparison plotting complete\n")
cat("=", rep("=", 70), "\n", sep = "")
cat(sprintf("Elapsed time: %.2f minutes\n", as.numeric(elapsed)))
