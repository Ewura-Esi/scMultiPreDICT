#!/usr/bin/env Rscript

# Collect scMultiPreDICT model outputs into standardized long tables.
#
# This script does not fit models. It only reads existing result folders and
# gathers:
#   1. gene-level metrics
#   2. per-cell predictions
#   3. feature-importance-like outputs
#
# The third table intentionally stores different importance sources together
# with an explicit Importance_Type column, because RF impurity importance,
# XGBoost gain, linear coefficients, SHAP values, and Transformer attention are
# related but not numerically interchangeable.

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0 || is.na(x) || identical(x, "")) y else x
}

usage <- function() {
  cat(
"Collect scMultiPreDICT model outputs for model comparison and interpretability.

Required:
  --results_root PATH       Arm result root, e.g. .../scRNA_only/results/models
  --arm ARM                 rna_only, atac_only, or combined
  --outdir PATH             Output directory

Common options:
  --datasets LIST           Comma-separated datasets. Omit for auto-discovery.
  --gene_set SET            HVG or Random_genes. Default: HVG
  --split SPLIT             Test, Val, Train, or all. Default: Test
  --models LIST             Comma-separated models. Default: all supported
  --run_type TYPE           baseline, target_specific, or all. Default: baseline
  --feature_approach VALUE  peak_approach, bins_500bp_genomewide, none, or all.
                            Default: none for RNA-only, peak_approach otherwise.
  --k_filter VALUE          Path token to keep. Default: k20
  --hvg_filter VALUE        Path token to keep. Default: arm-specific
  --rf_label VALUE          RF path token to keep. Default: rf100_seed123
  --nn_label VALUE          Neural-net architecture token. Default: Three_hidden_layer
  --xgb_label VALUE         XGBoost hyperparameter token. Default: empty
  --resnet_label VALUE      ResNet hyperparameter token. Default: empty
  --transformer_label VALUE Transformer hyperparameter token. Default: empty

Output controls:
  --include_metrics BOOL       Default: true
  --include_predictions BOOL   Default: true
  --include_importance BOOL    Default: true
  --include_shap BOOL          Default: true
  --shap_root PATH             Optional extra root to scan for shap_feature_importance.csv

Outputs:
  model_metrics_long.csv
  model_predictions_long.csv
  model_feature_importance_long.csv
  model_collection_manifest.csv
\n"
  )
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

as_bool <- function(x, default = FALSE) {
  x <- x %||% if (default) "true" else "false"
  tolower(trimws(x)) %in% c("1", "true", "t", "yes", "y")
}

split_csv <- function(x) {
  x <- trimws(x %||% "")
  if (!nzchar(x)) return(character())
  trimws(strsplit(x, ",", fixed = TRUE)[[1]])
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

read_csv_quiet <- function(path) {
  tryCatch(
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
}

write_csv_if_any <- function(df, path) {
  utils::write.csv(df, path, row.names = FALSE)
}

normalize_model <- function(x) {
  key <- tolower(gsub("[^A-Za-z0-9]+", "", x))
  ifelse(grepl("randomforest|rf", key), "RandomForest",
    ifelse(grepl("xgboost|xgb", key), "XGBoost",
      ifelse(grepl("deepnn|neuralnet|mlp|^nn$", key), "NeuralNet",
        ifelse(grepl("resnet", key), "RESNET",
          ifelse(grepl("transformer", key), "Transformer",
            ifelse(grepl("^ols$", key), "OLS",
              ifelse(grepl("ridge", key), "Ridge",
                ifelse(grepl("lasso", key) & !grepl("elastic", key), "Lasso",
                  ifelse(grepl("elasticnet|enet", key), "ElasticNet", x)))))))))
}

label_transformer_variant <- function(model, source_file) {
  if (!identical(model, "Transformer")) return(model)
  label <- "Transformer"
  if (grepl("/unified_[^/]*/", source_file)) label <- "Transformer_unified"
  if (grepl("/two_tower_[^/]*/", source_file)) label <- "Transformer_twotower"
  if (grepl("/(attnpool|attention)[^/]*/", source_file, ignore.case = TRUE)) {
    label <- paste0(label, "_attention")
  }
  label
}

path_has <- function(path, token) {
  if (is.null(token) || !nzchar(token) || identical(token, "all")) {
    return(rep(TRUE, length(path)))
  }
  token <- gsub("([\\W])", "\\\\\\1", token)
  grepl(paste0("(^|/)", token, "(/|$)"), path, ignore.case = TRUE)
}

path_run_type <- function(path) {
  ifelse(grepl("/target-specific/", path, ignore.case = TRUE), "target_specific", "baseline")
}

dataset_from_path <- function(path, results_root, model_dir) {
  root <- normalizePath(results_root, mustWork = FALSE)
  rel <- sub(paste0("^", root, "/?"), "", normalizePath(path, mustWork = FALSE))
  rel <- sub(paste0("^", model_dir, "/"), "", rel, fixed = FALSE)
  vapply(strsplit(rel, "/", fixed = TRUE), function(x) x[[1]], character(1))
}

gene_from_gene_dir <- function(gene_dir) {
  basename(gene_dir)
}

keep_path <- function(paths, run_type, feature_approach, k_filter, hvg_filter, label_filter = NULL) {
  if (!length(paths)) return(paths)
  ok <- rep(TRUE, length(paths))
  if (!identical(run_type, "all")) ok <- ok & path_run_type(paths) == run_type
  ok <- ok & path_has(paths, k_filter)
  ok <- ok & path_has(paths, hvg_filter)
  if (!is.null(label_filter) && nzchar(label_filter)) ok <- ok & path_has(paths, label_filter)
  if (!identical(feature_approach, "all") && !identical(feature_approach, "none")) {
    ok <- ok & path_has(paths, feature_approach)
  }
  paths[ok]
}

model_specs <- function(opts) {
  list(
    list(dir = "LINEAR_AND_TREE_BASED", label = opts$rf_label %||% "rf100_seed123"),
    list(dir = "XGBOOST", label = opts$xgb_label %||% ""),
    list(dir = "NEURAL_NETWORKS", label = opts$nn_label %||% "Three_hidden_layer"),
    list(dir = "RESNET", label = opts$resnet_label %||% ""),
    list(dir = "TRANSFORMER", label = opts$transformer_label %||% "")
  )
}

find_metric_paths <- function(results_root, model_dir, datasets, gene_set,
                              run_type, feature_approach, k_filter, hvg_filter,
                              label_filter) {
  model_root <- file.path(results_root, model_dir)
  if (!dir.exists(model_root)) return(character())

  roots <- if (length(datasets)) file.path(model_root, datasets) else model_root
  roots <- roots[dir.exists(roots)]
  if (!length(roots)) return(character())

  metric_paths <- unlist(
    lapply(roots, list.files, pattern = "^metrics\\.csv$", recursive = TRUE, full.names = TRUE),
    use.names = FALSE
  )
  metric_paths <- metric_paths[grepl(paste0("/", gene_set, "/[^/]+/metrics\\.csv$"), metric_paths)]
  keep_path(metric_paths, run_type, feature_approach, k_filter, hvg_filter, label_filter)
}

find_aggregate_metric_paths <- function(results_root, model_dir, datasets, gene_set,
                                        run_type, feature_approach, k_filter, hvg_filter,
                                        label_filter) {
  model_root <- file.path(results_root, model_dir)
  if (!dir.exists(model_root)) return(character())

  roots <- if (length(datasets)) file.path(model_root, datasets) else model_root
  roots <- roots[dir.exists(roots)]
  if (!length(roots)) return(character())

  paths <- unlist(
    lapply(roots, list.files, pattern = "^(aggregated_metrics|all_genes_combined_metrics)\\.csv$",
           recursive = TRUE, full.names = TRUE),
    use.names = FALSE
  )
  paths <- paths[grepl(paste0("/", gene_set, "/(aggregated_metrics|all_genes_combined_metrics)\\.csv$"), paths)]
  keep_path(paths, run_type, feature_approach, k_filter, hvg_filter, label_filter)
}

collect_metrics <- function(metric_paths, aggregate_paths, results_root, model_dir,
                            arm, split, wanted_models) {
  # Prefer per-gene metrics because they map cleanly to prediction and
  # importance folders. Aggregate files are a fallback for legacy runs.
  paths <- if (length(metric_paths)) unique(metric_paths) else unique(aggregate_paths)
  items <- lapply(paths, function(path) {
    df <- read_csv_quiet(path)
    if (is.null(df) || !nrow(df)) return(NULL)
    if (!all(c("Model", "Split", "Gene") %in% names(df))) return(NULL)

    for (col in c("RMSE", "R2", "Pearson", "Spearman")) {
      if (!col %in% names(df)) df[[col]] <- NA_real_
    }

    df$Dataset <- dataset_from_path(path, results_root, model_dir)
    df$Arm <- arm
    df$Run_Type <- path_run_type(path)
    df$Source_Model_Dir <- model_dir
    df$Source_File <- path
    df$Model <- normalize_model(df$Model)
    df$Model <- vapply(seq_len(nrow(df)), function(i) {
      label_transformer_variant(df$Model[[i]], df$Source_File[[i]])
    }, character(1))

    if (!identical(split, "all")) df <- df[df$Split == split, , drop = FALSE]
    if (length(wanted_models)) {
      df <- df[normalize_model(df$Model) %in% wanted_models | df$Model %in% wanted_models, , drop = FALSE]
    }
    df
  })
  bind_rows_fill(items)
}

prediction_split_from_file <- function(path) {
  sub("^predictions_([A-Za-z]+)\\.csv$", "\\1", basename(path))
}

collect_predictions <- function(metric_paths, results_root, model_dir,
                                arm, split, wanted_models) {
  items <- lapply(metric_paths, function(metric_path) {
    gene_dir <- dirname(metric_path)
    pred_paths <- list.files(gene_dir, pattern = "^predictions_(train|val|test)\\.csv$",
                             full.names = TRUE)
    if (!identical(split, "all")) {
      pred_paths <- pred_paths[tolower(prediction_split_from_file(pred_paths)) == tolower(split)]
    }
    if (!length(pred_paths)) return(NULL)

    dataset <- dataset_from_path(metric_path, results_root, model_dir)
    gene <- gene_from_gene_dir(gene_dir)
    run_type <- path_run_type(metric_path)

    bind_rows_fill(lapply(pred_paths, function(pred_path) {
      df <- read_csv_quiet(pred_path)
      if (is.null(df) || !nrow(df)) return(NULL)

      cell_col <- intersect(c("Cell_ID", "Cell", "cell", "cell_id", "Metacell_ID"), names(df))[1]
      actual_col <- intersect(c("Actual", "Observed", "Truth", "Expression"), names(df))[1]
      if (is.na(cell_col) || is.na(actual_col)) return(NULL)

      pred_cols <- setdiff(names(df), c(cell_col, actual_col))
      if (!length(pred_cols)) return(NULL)

      rows <- lapply(pred_cols, function(col) {
        model <- label_transformer_variant(normalize_model(col), pred_path)
        if (length(wanted_models) &&
            !(normalize_model(model) %in% wanted_models || model %in% wanted_models)) {
          return(NULL)
        }
        data.frame(
          Dataset = dataset,
          Arm = arm,
          Gene = gene,
          Split = tools::toTitleCase(tolower(prediction_split_from_file(pred_path))),
          Model = model,
          Cell_ID = df[[cell_col]],
          Actual = suppressWarnings(as.numeric(df[[actual_col]])),
          Predicted = suppressWarnings(as.numeric(df[[col]])),
          Run_Type = run_type,
          Source_Model_Dir = model_dir,
          Source_File = pred_path,
          stringsAsFactors = FALSE
        )
      })
      bind_rows_fill(rows)
    }))
  })
  bind_rows_fill(items)
}

first_existing_col <- function(df, candidates) {
  hit <- intersect(candidates, names(df))
  if (length(hit)) hit[[1]] else NA_character_
}

standardize_importance <- function(df, dataset, arm, gene, split, model, run_type,
                                   type, value_col, feature_col, source_file,
                                   signed_col = NULL, extra_cols = character()) {
  if (is.null(df) || !nrow(df) || is.na(feature_col) || is.na(value_col)) return(NULL)

  out <- data.frame(
    Dataset = dataset,
    Arm = arm,
    Gene = gene,
    Split = split,
    Model = model,
    Feature = as.character(df[[feature_col]]),
    Importance_Type = type,
    Importance_Value = suppressWarnings(as.numeric(df[[value_col]])),
    Signed_Value = if (!is.null(signed_col) && signed_col %in% names(df)) {
      suppressWarnings(as.numeric(df[[signed_col]]))
    } else {
      NA_real_
    },
    Run_Type = run_type,
    Source_File = source_file,
    stringsAsFactors = FALSE
  )

  if ("Original_Feature" %in% names(df)) out$Original_Feature <- as.character(df$Original_Feature)
  if ("Modality" %in% names(df)) out$Modality <- as.character(df$Modality)
  if ("Source" %in% names(df)) out$Feature_Source <- as.character(df$Source)

  for (col in extra_cols) {
    if (col %in% names(df)) out[[col]] <- df[[col]]
  }

  out <- out[!is.na(out$Importance_Value), , drop = FALSE]
  if (!nrow(out)) return(NULL)

  ord <- order(abs(out$Importance_Value), decreasing = TRUE, na.last = TRUE)
  out <- out[ord, , drop = FALSE]
  out$Rank_Within_Gene_Model <- seq_len(nrow(out))
  out
}

collect_importance_from_gene_dir <- function(metric_path, results_root, model_dir,
                                             arm, split, wanted_models, include_shap) {
  gene_dir <- dirname(metric_path)
  dataset <- dataset_from_path(metric_path, results_root, model_dir)
  gene <- gene_from_gene_dir(gene_dir)
  run_type <- path_run_type(metric_path)

  items <- list()

  rf_file <- file.path(gene_dir, "rf_importance.csv")
  if (file.exists(rf_file) &&
      (!length(wanted_models) || "RandomForest" %in% wanted_models)) {
    df <- read_csv_quiet(rf_file)
    items[[length(items) + 1]] <- standardize_importance(
      df, dataset, arm, gene, split, "RandomForest", run_type,
      "rf_impurity_importance",
      first_existing_col(df, c("Importance", "MeanDecreaseGini", "IncNodePurity")),
      first_existing_col(df, c("Feature", "feature", "Predictor")),
      rf_file
    )
  }

  xgb_file <- file.path(gene_dir, "xgb_importance.csv")
  if (file.exists(xgb_file) &&
      (!length(wanted_models) || "XGBoost" %in% wanted_models)) {
    df <- read_csv_quiet(xgb_file)
    feature_col <- first_existing_col(df, c("Feature", "feature", "Predictor"))
    for (metric in intersect(c("Gain", "Cover", "Frequency"), names(df))) {
      items[[length(items) + 1]] <- standardize_importance(
        df, dataset, arm, gene, split, "XGBoost", run_type,
        paste0("xgboost_", tolower(metric)),
        metric, feature_col, xgb_file
      )
    }
  }

  coef_map <- c(
    coefficients_ols = "OLS",
    coefficients_ridge = "Ridge",
    coefficients_lasso = "Lasso",
    coefficients_enet = "ElasticNet"
  )
  for (stem in names(coef_map)) {
    model <- coef_map[[stem]]
    if (length(wanted_models) && !(model %in% wanted_models)) next
    coef_file <- file.path(gene_dir, paste0(stem, ".csv"))
    if (!file.exists(coef_file)) next
    df <- read_csv_quiet(coef_file)
    items[[length(items) + 1]] <- standardize_importance(
      df, dataset, arm, gene, split, model, run_type,
      "linear_coefficient",
      first_existing_col(df, c("Coefficient", "Estimate", "coef", "value")),
      first_existing_col(df, c("Feature", "feature", "Predictor")),
      coef_file,
      signed_col = first_existing_col(df, c("Coefficient", "Estimate", "coef", "value"))
    )
  }

  attn_file <- file.path(gene_dir, "attention_pooling_weights.csv")
  if (file.exists(attn_file) &&
      (!length(wanted_models) || any(grepl("^Transformer", wanted_models)))) {
    df <- read_csv_quiet(attn_file)
    feature_col <- first_existing_col(df, c("Feature", "feature"))
    value_col <- first_existing_col(df, c("Mean_Attention", "Attention", "attention"))
    if (!is.na(value_col) && !is.na(feature_col)) {
      if (!identical(split, "all") && "Split" %in% names(df)) {
        df <- df[df$Split == split, , drop = FALSE]
      }
      if (!nrow(df)) {
        items[[length(items) + 1]] <- NULL
      } else {
        items[[length(items) + 1]] <- standardize_importance(
          df, dataset, arm, gene, split,
          label_transformer_variant("Transformer", attn_file),
          run_type,
          "transformer_attention_pooling",
          value_col, feature_col, attn_file
        )
      }
    }
  }

  if (include_shap) {
    shap_files <- list.files(gene_dir, pattern = "^shap_feature_importance\\.csv$",
                             recursive = TRUE, full.names = TRUE)
    for (shap_file in shap_files) {
      df <- read_csv_quiet(shap_file)
      feature_col <- first_existing_col(df, c("Feature", "feature"))
      value_col <- first_existing_col(df, c("MeanAbsSHAP", "mean_abs_shap", "Mean_ABS_SHAP",
                                            "Importance", "importance"))
      signed_col <- first_existing_col(df, c("MeanSHAP", "mean_shap", "Mean_SHAP"))
      model <- normalize_model(df$ModelBackend[[1]] %||% df$ModelSource[[1]] %||% "SHAP")
      items[[length(items) + 1]] <- standardize_importance(
        df, dataset, arm, gene, split, model, run_type,
        "mean_abs_shap",
        value_col, feature_col, shap_file,
        signed_col = signed_col,
        extra_cols = c("ModelBackend", "ModelSource", "SHAPExplainer", "N_Cells_Explained")
      )
    }
  }

  bind_rows_fill(items)
}

collect_extra_shap <- function(shap_root, arm, split) {
  if (is.null(shap_root) || !nzchar(shap_root) || !dir.exists(shap_root)) return(data.frame())
  paths <- list.files(shap_root, pattern = "^shap_feature_importance\\.csv$",
                      recursive = TRUE, full.names = TRUE)
  if (!length(paths)) return(data.frame())
  bind_rows_fill(lapply(paths, function(path) {
    df <- read_csv_quiet(path)
    if (is.null(df) || !nrow(df)) return(NULL)
    feature_col <- first_existing_col(df, c("Feature", "feature"))
    value_col <- first_existing_col(df, c("MeanAbsSHAP", "mean_abs_shap", "Mean_ABS_SHAP",
                                          "Importance", "importance"))
    signed_col <- first_existing_col(df, c("MeanSHAP", "mean_shap", "Mean_SHAP"))
    gene <- df$Gene[[1]] %||% basename(dirname(path))
    gene_set <- df$GeneSet[[1]] %||% NA_character_
    model <- normalize_model(df$ModelBackend[[1]] %||% df$ModelSource[[1]] %||% "SHAP")
    out <- standardize_importance(
      df, dataset = NA_character_, arm = arm, gene = gene, split = split,
      model = model, run_type = path_run_type(path),
      type = "mean_abs_shap",
      value_col = value_col, feature_col = feature_col, source_file = path,
      signed_col = signed_col,
      extra_cols = c("ModelBackend", "ModelSource", "SHAPExplainer", "N_Cells_Explained")
    )
    if (!is.null(out)) out$GeneSet <- gene_set
    out
  }))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) || any(args %in% c("-h", "--help"))) {
    usage()
    return(invisible(0))
  }
  opts <- parse_args(args)

  results_root <- opts$results_root %||% stop("--results_root is required", call. = FALSE)
  arm <- opts$arm %||% stop("--arm is required", call. = FALSE)
  outdir <- opts$outdir %||% stop("--outdir is required", call. = FALSE)
  gene_set <- opts$gene_set %||% "HVG"
  split <- opts$split %||% "Test"
  run_type <- opts$run_type %||% "baseline"
  feature_approach <- opts$feature_approach %||% if (identical(arm, "rna_only")) "none" else "peak_approach"
  k_filter <- opts$k_filter %||% "k20"
  hvg_filter <- opts$hvg_filter %||% switch(
    arm,
    rna_only = "hvg1000",
    atac_only = "w250kb",
    combined = "w250kb_hvg1000",
    "all"
  )
  datasets <- split_csv(opts$datasets %||% "")
  wanted_models <- normalize_model(split_csv(opts$models %||%
    "OLS,Ridge,Lasso,ElasticNet,RandomForest,XGBoost,NeuralNet,RESNET,Transformer"))

  include_metrics <- as_bool(opts$include_metrics, TRUE)
  include_predictions <- as_bool(opts$include_predictions, TRUE)
  include_importance <- as_bool(opts$include_importance, TRUE)
  include_shap <- as_bool(opts$include_shap, TRUE)

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  cat("Collecting scMultiPreDICT model outputs\n")
  cat("  results_root:     ", results_root, "\n", sep = "")
  cat("  arm:              ", arm, "\n", sep = "")
  cat("  datasets:         ", if (length(datasets)) paste(datasets, collapse = ", ") else "auto-discovery", "\n", sep = "")
  cat("  gene_set:         ", gene_set, "\n", sep = "")
  cat("  split:            ", split, "\n", sep = "")
  cat("  models:           ", paste(wanted_models, collapse = ", "), "\n", sep = "")
  cat("  run_type:         ", run_type, "\n", sep = "")
  cat("  feature_approach: ", feature_approach, "\n", sep = "")
  cat("  outdir:           ", outdir, "\n\n", sep = "")

  specs <- model_specs(opts)

  metric_path_items <- list()
  aggregate_path_items <- list()
  manifest_items <- list()

  for (spec in specs) {
    metric_paths <- find_metric_paths(
      results_root, spec$dir, datasets, gene_set,
      run_type, feature_approach, k_filter, hvg_filter, spec$label
    )
    aggregate_paths <- find_aggregate_metric_paths(
      results_root, spec$dir, datasets, gene_set,
      run_type, feature_approach, k_filter, hvg_filter, spec$label
    )

    metric_path_items[[spec$dir]] <- metric_paths
    aggregate_path_items[[spec$dir]] <- aggregate_paths
    manifest_items[[length(manifest_items) + 1]] <- data.frame(
      Source_Model_Dir = spec$dir,
      Label_Filter = spec$label,
      N_Per_Gene_Metric_Files = length(metric_paths),
      N_Aggregate_Metric_Files = length(aggregate_paths),
      stringsAsFactors = FALSE
    )
  }

  all_metric_paths <- unique(unlist(metric_path_items, use.names = FALSE))
  all_aggregate_paths <- unique(unlist(aggregate_path_items, use.names = FALSE))

  metrics <- data.frame()
  if (include_metrics) {
    metrics <- bind_rows_fill(lapply(specs, function(spec) {
      collect_metrics(
        metric_path_items[[spec$dir]],
        aggregate_path_items[[spec$dir]],
        results_root, spec$dir, arm, split, wanted_models
      )
    }))
    write_csv_if_any(metrics, file.path(outdir, "model_metrics_long.csv"))
  }

  predictions <- data.frame()
  if (include_predictions) {
    predictions <- bind_rows_fill(lapply(specs, function(spec) {
      collect_predictions(
        metric_path_items[[spec$dir]],
        results_root, spec$dir, arm, split, wanted_models
      )
    }))
    write_csv_if_any(predictions, file.path(outdir, "model_predictions_long.csv"))
  }

  importance <- data.frame()
  if (include_importance) {
    importance <- bind_rows_fill(lapply(specs, function(spec) {
      bind_rows_fill(lapply(metric_path_items[[spec$dir]], function(metric_path) {
        collect_importance_from_gene_dir(
          metric_path, results_root, spec$dir, arm, split, wanted_models, include_shap
        )
      }))
    }))
    extra_shap <- if (include_shap) collect_extra_shap(opts$shap_root %||% "", arm, split) else data.frame()
    importance <- bind_rows_fill(list(importance, extra_shap))
    write_csv_if_any(importance, file.path(outdir, "model_feature_importance_long.csv"))
  }

  manifest <- bind_rows_fill(manifest_items)
  manifest$N_Metric_Rows <- nrow(metrics)
  manifest$N_Prediction_Rows <- nrow(predictions)
  manifest$N_Importance_Rows <- nrow(importance)
  manifest$Results_Root <- results_root
  manifest$Arm <- arm
  manifest$Gene_Set <- gene_set
  manifest$Split <- split
  manifest$Run_Type <- run_type
  manifest$Feature_Approach <- feature_approach
  write_csv_if_any(manifest, file.path(outdir, "model_collection_manifest.csv"))

  cat("Done.\n")
  cat("  metric files found:     ", length(all_metric_paths) + length(all_aggregate_paths), "\n", sep = "")
  cat("  metric rows:            ", nrow(metrics), "\n", sep = "")
  cat("  prediction rows:        ", nrow(predictions), "\n", sep = "")
  cat("  importance rows:        ", nrow(importance), "\n", sep = "")
  invisible(0)
}

if (identical(environment(), globalenv())) {
  tryCatch(
    main(),
    error = function(e) {
      message("ERROR: ", conditionMessage(e))
      quit(status = 1)
    }
  )
}
