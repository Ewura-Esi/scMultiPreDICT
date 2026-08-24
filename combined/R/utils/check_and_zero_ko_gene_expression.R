#!/usr/bin/env Rscript

# Check whether a knocked-out gene still has nonzero expression in KO cells and,
# if requested, save a Seurat object where that gene is zeroed only in KO cells.
#
# This is intended for CRISPR cross-dataset generalization, for example:
# train WT -> predict KO and train KO -> predict WT after making sure the KO
# gene does not leak residual expression into the KO feature matrix.

message2 <- function(...) {
  cat(sprintf(...), "\n")
}

usage <- function() {
  cat(
    paste(
      "Usage:",
      "  Rscript combined/R/utils/check_and_zero_ko_gene_expression.R \\",
      "    --seurat-in INPUT.rds \\",
      "    --seurat-out OUTPUT.zeroed.rds \\",
      "    --gene T \\",
      "    --assay RNA \\",
      "    --condition-col CONDITION_COLUMN \\",
      "    --ko-value KO_VALUE \\",
      "    --report-out REPORT.csv",
      "",
      "Optional:",
      "  --ko-regex true              Treat --ko-value as a regular expression",
      "  --wt-value WT_VALUE          Also report/subset WT cells",
      "  --wt-out WT.rds              Save WT-only object",
      "  --ko-out KO.zeroed.rds       Save KO-only zeroed object",
      "  --all-cells-as-ko true       Use all cells as KO cells when no condition column is available",
      "  --dry-run true               Report only; do not write objects",
      "",
      sep = "\n"
    )
  )
}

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

load_seurat_packages <- function() {
  suppressPackageStartupMessages({
    if (!requireNamespace("Seurat", quietly = TRUE)) {
      stop("The Seurat package is required.")
    }
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      stop("The SeuratObject package is required.")
    }
  })
}

get_layers <- function(obj, assay) {
  layers <- tryCatch(
    SeuratObject::Layers(obj, assay = assay),
    error = function(e) character(0)
  )

  if (length(layers) == 0) {
    layers <- c("counts", "data", "scale.data")
  }
  unique(layers)
}

get_layer_matrix <- function(obj, assay, layer) {
  mat <- tryCatch(
    SeuratObject::LayerData(obj, assay = assay, layer = layer),
    error = function(e) NULL
  )

  if (is.null(mat)) {
    mat <- tryCatch(
      Seurat::GetAssayData(obj, assay = assay, slot = layer),
      error = function(e) NULL
    )
  }
  mat
}

set_layer_matrix <- function(obj, assay, layer, mat) {
  updated <- tryCatch(
    {
      SeuratObject::LayerData(obj, assay = assay, layer = layer) <- mat
      obj
    },
    error = function(e) NULL
  )

  if (!is.null(updated)) {
    return(updated)
  }

  tryCatch(
    Seurat::SetAssayData(obj, assay = assay, slot = layer, new.data = mat),
    error = function(e) {
      stop(sprintf(
        "Could not write assay '%s' layer/slot '%s': %s",
        assay,
        layer,
        conditionMessage(e)
      ))
    }
  )
}

summarize_gene_layer <- function(mat, gene, cells, group_name, layer_name) {
  if (is.null(mat)) {
    return(NULL)
  }

  gene_in_rows <- gene %in% rownames(mat)
  gene_in_cols <- gene %in% colnames(mat)

  if (!gene_in_rows && !gene_in_cols) {
    return(NULL)
  }

  if (gene_in_rows) {
    layer_cells <- intersect(cells, colnames(mat))
    if (length(layer_cells) == 0) {
      return(NULL)
    }
    values <- as.numeric(mat[gene, layer_cells, drop = TRUE])
  } else {
    layer_cells <- intersect(cells, rownames(mat))
    if (length(layer_cells) == 0) {
      return(NULL)
    }
    values <- as.numeric(mat[layer_cells, gene, drop = TRUE])
  }

  data.frame(
    layer = layer_name,
    group = group_name,
    cells = length(values),
    nonzero_cells = sum(values != 0, na.rm = TRUE),
    pct_nonzero = ifelse(length(values) > 0, mean(values != 0, na.rm = TRUE), NA_real_),
    mean = ifelse(length(values) > 0, mean(values, na.rm = TRUE), NA_real_),
    median = ifelse(length(values) > 0, median(values, na.rm = TRUE), NA_real_),
    max = ifelse(length(values) > 0, max(values, na.rm = TRUE), NA_real_),
    stringsAsFactors = FALSE
  )
}

zero_gene_in_layer <- function(mat, gene, cells) {
  if (is.null(mat)) {
    return(mat)
  }

  gene_in_rows <- gene %in% rownames(mat)
  gene_in_cols <- gene %in% colnames(mat)

  if (!gene_in_rows && !gene_in_cols) {
    return(mat)
  }

  if (gene_in_rows) {
    layer_cells <- intersect(cells, colnames(mat))
    if (length(layer_cells) > 0) {
      mat[gene, layer_cells] <- 0
    }
  } else {
    layer_cells <- intersect(cells, rownames(mat))
    if (length(layer_cells) > 0) {
      mat[layer_cells, gene] <- 0
    }
  }

  mat
}

match_cells <- function(metadata, col, value, use_regex = FALSE) {
  if (!col %in% colnames(metadata)) {
    stop(sprintf(
      "Metadata column '%s' was not found. Available columns include: %s",
      col,
      paste(head(colnames(metadata), 30), collapse = ", ")
    ))
  }

  labels <- as.character(metadata[[col]])
  if (use_regex) {
    rownames(metadata)[grepl(value, labels)]
  } else {
    rownames(metadata)[labels == value]
  }
}

main <- function() {
  args <- parse_args(commandArgs(trailingOnly = TRUE))

  if (length(args) == 0 || arg_bool(args, "help", FALSE)) {
    usage()
    quit(save = "no", status = 0)
  }

  seurat_in <- arg_value(args, "seurat-in", required = TRUE)
  seurat_out <- arg_value(args, "seurat-out", default = NULL)
  report_out <- arg_value(args, "report-out", default = NULL)
  gene <- arg_value(args, "gene", default = "T")
  assay <- arg_value(args, "assay", default = "RNA")
  condition_col <- arg_value(args, "condition-col", default = NULL)
  ko_value <- arg_value(args, "ko-value", default = NULL)
  wt_value <- arg_value(args, "wt-value", default = NULL)
  wt_out <- arg_value(args, "wt-out", default = NULL)
  ko_out <- arg_value(args, "ko-out", default = NULL)
  ko_regex <- arg_bool(args, "ko-regex", FALSE)
  all_cells_as_ko <- arg_bool(args, "all-cells-as-ko", FALSE)
  dry_run <- arg_bool(args, "dry-run", FALSE)

  if (!file.exists(seurat_in)) {
    stop(sprintf("Input Seurat object not found: %s", seurat_in))
  }

  if (!dry_run && is.null(seurat_out) && is.null(ko_out) && is.null(wt_out)) {
    stop("Provide --seurat-out, --ko-out, or --wt-out, or use --dry-run true.")
  }

  load_seurat_packages()

  message2("Loading Seurat object: %s", seurat_in)
  obj <- readRDS(seurat_in)

  if (!assay %in% names(obj@assays)) {
    stop(sprintf(
      "Assay '%s' was not found. Available assays: %s",
      assay,
      paste(names(obj@assays), collapse = ", ")
    ))
  }

  metadata <- obj@meta.data

  if (all_cells_as_ko) {
    ko_cells <- colnames(obj)
  } else {
    if (is.null(condition_col) || is.null(ko_value)) {
      stop("Provide --condition-col and --ko-value, or use --all-cells-as-ko true.")
    }
    ko_cells <- match_cells(metadata, condition_col, ko_value, use_regex = ko_regex)
  }

  if (length(ko_cells) == 0) {
    stop("No KO cells matched the requested condition.")
  }

  wt_cells <- character(0)
  if (!is.null(condition_col) && !is.null(wt_value)) {
    wt_cells <- match_cells(metadata, condition_col, wt_value, use_regex = FALSE)
  }

  message2("Gene to check/zero: %s", gene)
  message2("Assay: %s", assay)
  message2("KO cells matched: %d", length(ko_cells))
  if (length(wt_cells) > 0) {
    message2("WT cells matched: %d", length(wt_cells))
  }

  layers <- get_layers(obj, assay)
  message2("Assay layers/slots to inspect: %s", paste(layers, collapse = ", "))

  before <- list()
  for (layer in layers) {
    mat <- get_layer_matrix(obj, assay, layer)
    before[[paste(layer, "KO", sep = "__")]] <- summarize_gene_layer(
      mat, gene, ko_cells, "KO_before_zeroing", layer
    )
    if (length(wt_cells) > 0) {
      before[[paste(layer, "WT", sep = "__")]] <- summarize_gene_layer(
        mat, gene, wt_cells, "WT", layer
      )
    }
  }
  before_df <- do.call(rbind, before[!vapply(before, is.null, logical(1))])

  if (is.null(before_df) || nrow(before_df) == 0) {
    stop(sprintf(
      "Gene '%s' was not found in assay '%s' layers/slots. Check the gene symbol.",
      gene,
      assay
    ))
  }

  message2("")
  message2("Expression before zeroing:")
  print(before_df, row.names = FALSE)

  if (!dry_run) {
    for (layer in layers) {
      mat <- get_layer_matrix(obj, assay, layer)
      if (is.null(mat)) {
        next
      }

      updated_mat <- zero_gene_in_layer(mat, gene, ko_cells)
      obj <- set_layer_matrix(obj, assay, layer, updated_mat)
    }
  }

  after <- list()
  for (layer in layers) {
    mat <- if (dry_run) get_layer_matrix(obj, assay, layer) else get_layer_matrix(obj, assay, layer)
    after[[paste(layer, "KO", sep = "__")]] <- summarize_gene_layer(
      mat, gene, ko_cells, ifelse(dry_run, "KO_dry_run", "KO_after_zeroing"), layer
    )
  }
  after_df <- do.call(rbind, after[!vapply(after, is.null, logical(1))])

  report_df <- rbind(before_df, after_df)

  message2("")
  if (dry_run) {
    message2("Dry run requested; no object was modified or saved.")
  } else {
    message2("Expression after zeroing:")
    print(after_df, row.names = FALSE)
  }

  if (!is.null(report_out)) {
    dir.create(dirname(report_out), recursive = TRUE, showWarnings = FALSE)
    write.csv(report_df, report_out, row.names = FALSE)
    message2("Saved expression report: %s", report_out)
  }

  if (!dry_run && !is.null(seurat_out)) {
    dir.create(dirname(seurat_out), recursive = TRUE, showWarnings = FALSE)
    saveRDS(obj, seurat_out)
    message2("Saved full zeroed Seurat object: %s", seurat_out)
  }

  if (!dry_run && !is.null(ko_out)) {
    dir.create(dirname(ko_out), recursive = TRUE, showWarnings = FALSE)
    saveRDS(obj[, ko_cells, drop = FALSE], ko_out)
    message2("Saved KO-only zeroed Seurat object: %s", ko_out)
  }

  if (!dry_run && !is.null(wt_out)) {
    if (length(wt_cells) == 0) {
      stop("--wt-out was provided, but no WT cells were matched. Provide --wt-value.")
    }
    dir.create(dirname(wt_out), recursive = TRUE, showWarnings = FALSE)
    saveRDS(obj[, wt_cells, drop = FALSE], wt_out)
    message2("Saved WT-only Seurat object: %s", wt_out)
  }

  message2("Done.")
}

tryCatch(
  main(),
  error = function(e) {
    message("ERROR: ", conditionMessage(e))
    quit(save = "no", status = 1)
  }
)
