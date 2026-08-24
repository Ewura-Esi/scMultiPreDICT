#!/usr/bin/env Rscript

# Add or zero a knocked-out gene in a KO Seurat object.
#
# Use this when the WT object contains the KO gene, but the KO object does not.
# That usually means preprocessing filtered the gene out of KO because it had no
# detectable counts. For cross-dataset generalization we still want the KO object
# to carry the same gene row, with expression fixed at zero.

parse_args <- function(argv) {
  args <- list()
  i <- 1
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (!startsWith(key, "--")) {
      stop(sprintf("Unexpected argument: %s", key))
    }
    key <- sub("^--", "", key)
    value <- TRUE
    if (i < length(argv) && !startsWith(argv[[i + 1]], "--")) {
      value <- argv[[i + 1]]
      i <- i + 1
    }
    args[[key]] <- value
    i <- i + 1
  }
  args
}

arg_value <- function(args, name, default = NULL, required = FALSE) {
  value <- args[[name]]
  if (is.null(value)) {
    if (required) {
      stop(sprintf("Missing required argument --%s", name))
    }
    return(default)
  }
  value
}

arg_bool <- function(args, name, default = FALSE) {
  value <- args[[name]]
  if (is.null(value)) {
    return(default)
  }
  if (is.logical(value)) {
    return(value)
  }
  tolower(as.character(value)) %in% c("1", "true", "t", "yes", "y")
}

load_packages <- function() {
  suppressPackageStartupMessages({
    if (!requireNamespace("Seurat", quietly = TRUE)) {
      stop("The Seurat package is required.")
    }
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      stop("The SeuratObject package is required.")
    }
    if (!requireNamespace("Matrix", quietly = TRUE)) {
      stop("The Matrix package is required.")
    }
  })
}

get_counts_matrix <- function(obj, assay) {
  mat <- tryCatch(
    SeuratObject::LayerData(obj, assay = assay, layer = "counts"),
    error = function(e) NULL
  )

  if (is.null(mat)) {
    mat <- tryCatch(
      Seurat::GetAssayData(obj, assay = assay, layer = "counts"),
      error = function(e) NULL
    )
  }

  if (is.null(mat)) {
    mat <- tryCatch(
      Seurat::GetAssayData(obj, assay = assay, slot = "counts"),
      error = function(e) NULL
    )
  }

  if (is.null(mat)) {
    stop(sprintf("Could not read counts from assay '%s'.", assay))
  }

  mat
}

set_counts_assay <- function(obj, assay, counts) {
  if ("CreateAssay5Object" %in% getNamespaceExports("SeuratObject")) {
    new_assay <- SeuratObject::CreateAssay5Object(counts = counts)
  } else {
    new_assay <- Seurat::CreateAssayObject(counts = counts)
  }

  old_default <- SeuratObject::DefaultAssay(obj)
  obj[[assay]] <- new_assay
  if (!is.null(old_default) && old_default == assay) {
    SeuratObject::DefaultAssay(obj) <- assay
  }
  obj
}

summarize_gene <- function(counts, gene) {
  if (!gene %in% rownames(counts)) {
    return(data.frame(
      gene = gene,
      present = FALSE,
      cells = ncol(counts),
      nonzero_cells = 0L,
      pct_nonzero = 0,
      mean = 0,
      max = 0,
      stringsAsFactors = FALSE
    ))
  }

  values <- as.numeric(counts[gene, , drop = TRUE])
  data.frame(
    gene = gene,
    present = TRUE,
    cells = length(values),
    nonzero_cells = sum(values != 0, na.rm = TRUE),
    pct_nonzero = mean(values != 0, na.rm = TRUE),
    mean = mean(values, na.rm = TRUE),
    max = max(values, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

main <- function() {
  args <- parse_args(commandArgs(trailingOnly = TRUE))

  seurat_in <- arg_value(args, "seurat-in", required = TRUE)
  seurat_out <- arg_value(args, "seurat-out", required = TRUE)
  report_out <- arg_value(args, "report-out", default = NULL)
  gene <- arg_value(args, "gene", default = "T")
  assay <- arg_value(args, "assay", default = "RNA")
  dry_run <- arg_bool(args, "dry-run", FALSE)

  if (!file.exists(seurat_in)) {
    stop(sprintf("Input Seurat object not found: %s", seurat_in))
  }

  load_packages()

  cat(sprintf("Loading KO Seurat object: %s\n", seurat_in))
  obj <- readRDS(seurat_in)

  if (!assay %in% names(obj@assays)) {
    stop(sprintf(
      "Assay '%s' was not found. Available assays: %s",
      assay,
      paste(names(obj@assays), collapse = ", ")
    ))
  }

  counts <- get_counts_matrix(obj, assay)
  before <- summarize_gene(counts, gene)

  cat("Before:\n")
  print(before, row.names = FALSE)

  if (gene %in% rownames(counts)) {
    counts[gene, ] <- 0
    action <- "zeroed_existing_gene"
  } else {
    zero_row <- Matrix::Matrix(
      0,
      nrow = 1,
      ncol = ncol(counts),
      sparse = inherits(counts, "sparseMatrix")
    )
    rownames(zero_row) <- gene
    colnames(zero_row) <- colnames(counts)
    counts <- rbind(counts, zero_row)
    action <- "added_missing_gene_as_zero_row"
  }

  after <- summarize_gene(counts, gene)
  after$action <- action

  cat("After:\n")
  print(after, row.names = FALSE)

  before$state <- "before"
  before$action <- NA_character_
  after$state <- "after"
  report_cols <- c(
    "state", "gene", "present", "cells", "nonzero_cells",
    "pct_nonzero", "mean", "max", "action"
  )
  report <- rbind(before[, report_cols], after[, report_cols])

  if (!is.null(report_out)) {
    dir.create(dirname(report_out), recursive = TRUE, showWarnings = FALSE)
    write.csv(report, report_out, row.names = FALSE)
    cat(sprintf("Saved report: %s\n", report_out))
  }

  if (dry_run) {
    cat("Dry run requested; no object was saved.\n")
    return(invisible(NULL))
  }

  obj <- set_counts_assay(obj, assay, counts)

  dir.create(dirname(seurat_out), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, seurat_out)
  cat(sprintf("Saved KO object with zero-valued '%s': %s\n", gene, seurat_out))
}

tryCatch(
  main(),
  error = function(e) {
    message("ERROR: ", conditionMessage(e))
    quit(save = "no", status = 1)
  }
)
