#!/usr/bin/env Rscript

# Collect model-written runtime/memory audit files.
#
# This script reads per-gene model_resource_usage.csv files written by
# scMultiPreDICT model scripts. It is preferred over Slurm-accounting plots for
# fair internal model comparison because it separates models inside bundled
# jobs, especially RandomForest within the linear/tree step.

usage <- function() {
  cat(
"Collect scMultiPreDICT model resource usage.

Required:
  --roots LIST      Comma-separated arm=path entries, e.g.
                    rna_only=/path/scRNA_only/results/models,atac_only=/path/scATAC_only/results/models
  --outdir PATH     Output directory

Options:
  --datasets LIST   Optional comma-separated dataset filter
  --models LIST     Optional comma-separated model filter

Outputs:
  model_resource_usage_gene_level.csv
  model_resource_usage_dataset_model_summary.csv
\n"
  )
}

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0 || is.na(x) || identical(x, "")) y else x
}

parse_args <- function(args) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--")) stop("Unexpected argument: ", key, call. = FALSE)
    name <- sub("^--", "", key)
    if (i == length(args) || startsWith(args[[i + 1]], "--")) {
      out[[name]] <- "true"
      i <- i + 1
    } else {
      out[[name]] <- args[[i + 1]]
      i <- i + 2
    }
  }
  out
}

split_csv <- function(x) {
  x <- trimws(x %||% "")
  if (!nzchar(x)) character() else trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

bind_rows_fill <- function(items) {
  items <- items[!vapply(items, function(x) is.null(x) || !nrow(x), logical(1))]
  if (!length(items)) return(data.frame())
  all_names <- unique(unlist(lapply(items, names), use.names = FALSE))
  items <- lapply(items, function(x) {
    missing <- setdiff(all_names, names(x))
    for (m in missing) x[[m]] <- NA
    x[, all_names, drop = FALSE]
  })
  do.call(rbind, items)
}

parse_roots <- function(x) {
  parts <- split_csv(x)
  bind_rows_fill(lapply(parts, function(p) {
    if (grepl("=", p, fixed = TRUE)) {
      arm <- sub("=.*$", "", p)
      path <- sub("^[^=]+=", "", p)
    } else {
      path <- p
      arm <- NA_character_
    }
    data.frame(Arm = arm, Root = path, stringsAsFactors = FALSE)
  }))
}

normalize_model <- function(x) {
  y <- tolower(as.character(x))
  ifelse(grepl("randomforest|random_forest|rf", y), "RandomForest",
    ifelse(grepl("xgboost|xgb", y), "XGBoost",
      ifelse(grepl("neural|mlp|deepnn", y), "NeuralNet",
        ifelse(grepl("resnet", y), "RESNET",
          ifelse(grepl("transformer", y), "Transformer", as.character(x))))))
}

infer_dataset_from_path <- function(path, root) {
  rel <- sub(paste0("^", gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", normalizePath(root, mustWork = FALSE)), "/?"),
             "", normalizePath(path, mustWork = FALSE))
  parts <- strsplit(rel, "/", fixed = TRUE)[[1]]
  # Expected: MODEL/DATASET/.../GENE/model_resource_usage.csv
  if (length(parts) >= 2) parts[[2]] else NA_character_
}

read_one <- function(path, arm, root) {
  df <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
                 error = function(e) NULL)
  if (is.null(df) || !nrow(df)) return(NULL)
  if (!"Arm" %in% names(df) || all(is.na(df$Arm))) df$Arm <- arm
  if (!"Dataset" %in% names(df) || all(is.na(df$Dataset))) df$Dataset <- infer_dataset_from_path(path, root)
  if (!"Source_File" %in% names(df)) df$Source_File <- path
  if ("Model" %in% names(df)) df$Model <- normalize_model(df$Model)
  df
}

safe_median <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
safe_sum <- function(x) if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)
safe_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
pick_metric <- function(df, names_to_try) {
  for (nm in names_to_try) {
    if (nm %in% names(df)) return(df[[nm]])
  }
  rep(NA_real_, nrow(df))
}

summarise_usage <- function(df) {
  pieces <- split(df, paste(df$Arm, df$Dataset, df$Model, sep = "\r"))
  bind_rows_fill(lapply(pieces, function(x) {
    data.frame(
      Arm = x$Arm[[1]],
      Dataset = x$Dataset[[1]],
      Model = x$Model[[1]],
      N_Genes = length(unique(x$Gene)),
      Median_Gene_Wall_Seconds = safe_median(x$Wall_Seconds),
      Total_Gene_Wall_Hours = safe_sum(x$Wall_Seconds) / 3600,
      Median_Gene_CPU_Seconds = safe_median(pick_metric(x, c("Process_CPU_Seconds", "User_CPU_Seconds"))),
      Max_RSS_MB = safe_max(x$Max_RSS_MB),
      Median_RSS_MB = safe_median(x$Max_RSS_MB),
      Max_CUDA_Allocated_MB = safe_max(x$Peak_CUDA_Allocated_MB),
      Median_CUDA_Allocated_MB = safe_median(x$Peak_CUDA_Allocated_MB),
      stringsAsFactors = FALSE
    )
  }))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) || any(args %in% c("-h", "--help"))) {
    usage()
    return(invisible(0))
  }
  opts <- parse_args(args)
  roots <- parse_roots(opts$roots %||% "")
  if (!nrow(roots)) stop("--roots is required", call. = FALSE)
  outdir <- opts$outdir %||% stop("--outdir is required", call. = FALSE)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  all_files <- bind_rows_fill(lapply(seq_len(nrow(roots)), function(i) {
    root <- roots$Root[[i]]
    if (!dir.exists(root)) stop("Root does not exist: ", root, call. = FALSE)
    files <- list.files(root, pattern = "^model_resource_usage\\.csv$", recursive = TRUE,
                        full.names = TRUE)
    if (!length(files)) return(NULL)
    data.frame(Arm = roots$Arm[[i]], Root = root, File = files, stringsAsFactors = FALSE)
  }))
  if (!nrow(all_files)) stop("No model_resource_usage.csv files found.", call. = FALSE)

  df <- bind_rows_fill(Map(read_one, all_files$File, all_files$Arm, all_files$Root))
  if (!nrow(df)) stop("No readable resource usage rows found.", call. = FALSE)

  datasets <- split_csv(opts$datasets %||% "")
  models <- normalize_model(split_csv(opts$models %||% ""))
  if (length(datasets)) df <- df[df$Dataset %in% datasets, , drop = FALSE]
  if (length(models)) df <- df[df$Model %in% models, , drop = FALSE]
  if (!nrow(df)) stop("No rows left after filters.", call. = FALSE)

  summary <- summarise_usage(df)
  utils::write.csv(df, file.path(outdir, "model_resource_usage_gene_level.csv"), row.names = FALSE)
  utils::write.csv(summary, file.path(outdir, "model_resource_usage_dataset_model_summary.csv"), row.names = FALSE)

  cat("Wrote model resource usage to: ", outdir, "\n", sep = "")
  cat("Files read: ", nrow(all_files), "\n", sep = "")
  cat("Gene-level rows: ", nrow(df), "\n", sep = "")
  cat("Dataset-model rows: ", nrow(summary), "\n", sep = "")
}

if (identical(environment(), globalenv())) {
  tryCatch(main(), error = function(e) {
    message("ERROR: ", conditionMessage(e))
    quit(status = 1)
  })
}
