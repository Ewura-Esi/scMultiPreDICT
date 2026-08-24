#!/usr/bin/env Rscript
# ============================================================================
# Cross-Modality Benchmark Plotting
# ============================================================================
# Purpose:
# - Compare ATAC-only, RNA-only, and combined models from final saved results.
# - For a single dataset:
#     * plot summary-level median metrics as grouped points
#     * plot gene-level metric boxplots across models/modalities
# - For multiple datasets (or --dataset all):
#     * plot boxplots of dataset-level median metrics across datasets
#
# Inputs:
# - ATAC-only results root (expects LINEAR_AND_TREE_BASED / NEURAL_NETWORKS)
# - RNA-only results root
# - Combined results root
#
# Expected files discovered recursively:
# - summary_statistics.csv
# - aggregated_metrics.csv
# - all_genes_combined_metrics.csv
#
# Example:
#   Rscript shared/R/plot_cross_modality_benchmarks.R \
#     --atac-root /path/to/scATAC_only/results/models \
#     --rna-root /path/to/scRNA_only/results/models \
#     --combined-root /path/to/scRNA_scATAC/results/models \
#     --dataset Endo_Hypo \
#     --gene-set all \
#     --output-dir /path/to/benchmark_plots
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(tidyr)
})

# -----------------------------------------------------------------------------
# Argument parsing
# -----------------------------------------------------------------------------
parse_args <- function(args) {
  parsed <- list(
    atac_root = "",
    rna_root = "",
    combined_root = "",
    dataset = "all",
    gene_set = "all",
    split = "Test",
    boxplot_style = "standard",
    output_dir = file.path(".", "benchmark_plots")
  )

  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--")) {
      stop("Unexpected argument: ", key)
    }

    value <- if (i < length(args)) args[[i + 1L]] else NULL
    name <- sub("^--", "", key)
    name <- gsub("-", "_", name)

    if (is.null(value) || startsWith(value, "--")) {
      parsed[[name]] <- TRUE
      i <- i + 1L
    } else {
      parsed[[name]] <- value
      i <- i + 2L
    }
  }

  parsed
}

args <- parse_args(commandArgs(trailingOnly = TRUE))

if (isTRUE(args$help) || isTRUE(args$h)) {
  cat(
    "Usage:\n",
    "  Rscript shared/R/plot_cross_modality_benchmarks.R \\\n",
    "    --atac-root /path/to/scATAC_only/results/models \\\n",
    "    --rna-root /path/to/scRNA_only/results/models \\\n",
    "    --combined-root /path/to/scRNA_scATAC/results/models \\\n",
    "    [--dataset all|DATASET|DATASET1,DATASET2] \\\n",
    "    [--gene-set all|HVG|Random_genes|HVG,Random_genes] \\\n",
    "    [--split Test] \\\n",
    "    [--boxplot-style standard|template] \\\n",
    "    [--output-dir ./benchmark_plots]\n",
    sep = ""
  )
  quit(save = "no", status = 0)
}

required_args <- c("atac_root", "rna_root", "combined_root")
missing_args <- required_args[!nzchar(vapply(required_args, function(x) args[[x]], character(1)))]
if (length(missing_args) > 0) {
  stop("Missing required arguments: ", paste(missing_args, collapse = ", "))
}

normalized_roots <- vapply(required_args, function(arg_name) {
  normalizePath(path.expand(args[[arg_name]]), mustWork = FALSE)
}, character(1))

if (anyDuplicated(normalized_roots)) {
  duplicate_map <- split(names(normalized_roots), normalized_roots)
  duplicate_map <- duplicate_map[vapply(duplicate_map, length, integer(1)) > 1L]
  warning(
    "Some modality roots are identical. Please double-check the command:\n",
    paste(vapply(names(duplicate_map), function(root_path) {
      paste0("  ", paste(duplicate_map[[root_path]], collapse = ", "), " -> ", root_path)
    }, character(1)), collapse = "\n")
  )
}

# -----------------------------------------------------------------------------
# Constants and plotting helpers
# -----------------------------------------------------------------------------
modality_colors <- c(
  "ATAC-only" = "#56B4E9",  # Sky blue
  "RNA-only" = "#E69F00",   # Orange
  "Combined" = "#009E73"    # Bluish green
)

model_colors <- c(
  "OLS" = "#0072B2",
  "Ridge" = "#56B4E9",
  "Lasso" = "#009E73",
  "ElasticNet" = "#E69F00",
  "RandomForest" = "#D55E00",
  "DeepNN" = "#CC79A7"
)

model_box_colors <- c(
  "OLS" = "#999999",
  "Ridge" = "#0072B2",
  "Lasso" = "#009E73",
  "ElasticNet" = "#E69F00",
  "RandomForest" = "#D55E00",
  "DeepNN" = "#CC79A7"
)

modality_order <- names(modality_colors)
preferred_model_order <- c("OLS", "Ridge", "Lasso", "ElasticNet", "RandomForest", "DeepNN")
preferred_gene_set_order <- c("HVG", "Random_genes")
model_label_map <- c(
  "OLS" = "OLS",
  "Ridge" = "Ridge",
  "Lasso" = "Lasso",
  "ElasticNet" = "Elastic\nNet",
  "RandomForest" = "Random\nForest",
  "DeepNN" = "DeepNN"
)

theme_box_template <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 8)),
      plot.subtitle = element_text(hjust = 0.5, color = "grey30", margin = margin(b = 10)),
      axis.title = element_text(face = "bold"),
      axis.text.x = element_text(color = "black", angle = 0, hjust = 0.5),
      axis.text.y = element_text(color = "black"),
      strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.4),
      strip.text = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      panel.border = element_blank(),
      legend.position = "right",
      plot.margin = margin(15, 15, 15, 15)
    )
}

save_plot_dual <- function(plot_obj, filename, width = 10, height = 6, dpi = 600) {
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(filename, ".png"), plot = plot_obj, width = width, height = height, dpi = dpi)
  ggsave(paste0(filename, ".pdf"), plot = plot_obj, width = width, height = height, device = cairo_pdf)
}

normalize_split <- function(x) {
  x_lower <- tolower(trimws(as.character(x)))
  dplyr::case_when(
    x_lower %in% c("train", "training") ~ "Train",
    x_lower %in% c("val", "validation") ~ "Validation",
    x_lower %in% c("test", "testing") ~ "Test",
    TRUE ~ as.character(x)
  )
}

normalize_gene_set <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  x
}

parse_csv_list_arg <- function(x) {
  x <- trimws(as.character(x))
  if (!nzchar(x) || identical(tolower(x), "all")) {
    return("all")
  }
  trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

build_ordered_factor <- function(values, preferred_levels) {
  values <- as.character(values)
  extra_levels <- sort(setdiff(unique(values), preferred_levels))
  factor(values, levels = c(preferred_levels, extra_levels))
}

metric_specs <- list(
  R2 = list(
    summary_col = "Median_R2",
    gene_col = "R2",
    ylab_summary = "Median Test R2",
    ylab_gene = "Per-gene Test R2"
  ),
  Spearman = list(
    summary_col = "Median_Spearman",
    gene_col = "Spearman",
    ylab_summary = "Median Test Spearman",
    ylab_gene = "Per-gene Test Spearman"
  ),
  RMSE = list(
    summary_col = "Median_RMSE",
    gene_col = "RMSE",
    ylab_summary = "Median Test RMSE",
    ylab_gene = "Per-gene Test RMSE"
  )
)

metric_fill_scale <- function(metric_key, label) {
  scale_fill_gradientn(
    colours = hcl.colors(64, palette = "viridis"),
    na.value = "grey90",
    name = label
  )
}

# -----------------------------------------------------------------------------
# File discovery
# -----------------------------------------------------------------------------
infer_metric_file_metadata <- function(file_path) {
  norm_path <- normalizePath(file_path, mustWork = FALSE)
  parts <- strsplit(norm_path, .Platform$file.sep, fixed = TRUE)[[1]]

  idx_linear <- match("LINEAR_AND_TREE_BASED", parts)
  idx_nn <- match("NEURAL_NETWORKS", parts)

  if (!is.na(idx_linear)) {
    dataset <- if ((idx_linear + 1L) <= length(parts)) parts[[idx_linear + 1L]] else NA_character_
    family <- "linear_tree"
  } else if (!is.na(idx_nn)) {
    dataset <- if ((idx_nn + 1L) <= length(parts)) parts[[idx_nn + 1L]] else NA_character_
    family <- "deepnn"
  } else {
    return(NULL)
  }

  list(
    dataset = dataset,
    family = family,
    gene_set = basename(dirname(norm_path)),
    file = norm_path
  )
}

collect_metric_files <- function(root_dir, file_pattern, modality_label) {
  root_dir <- path.expand(root_dir)
  if (!dir.exists(root_dir)) {
    warning("Result root does not exist and will be skipped: ", root_dir)
    return(list())
  }

  files <- list.files(
    root_dir,
    recursive = TRUE,
    full.names = TRUE,
    pattern = file_pattern
  )

  files <- files[file.exists(files)]
  if (length(files) == 0) {
    return(list())
  }

  out <- lapply(files, function(file_path) {
    meta <- infer_metric_file_metadata(file_path)
    if (is.null(meta)) {
      return(NULL)
    }
    meta$modality <- modality_label
    meta
  })

  Filter(Negate(is.null), out)
}

read_metric_table <- function(file_path) {
  readr::read_csv(file_path, show_col_types = FALSE, progress = FALSE)
}

bind_summary_tables <- function(root_dir, modality_label) {
  files <- collect_metric_files(root_dir, "summary_statistics\\.csv$", modality_label)
  if (length(files) == 0) {
    return(NULL)
  }

  tables <- lapply(files, function(meta) {
    dat <- read_metric_table(meta$file)
    dat$Dataset <- meta$dataset
    dat$GeneSet <- meta$gene_set
    dat$Modality <- meta$modality
    dat$SourceFamily <- meta$family
    dat$SourceFile <- meta$file
    dat
  })

  bind_rows(tables)
}

bind_gene_metric_tables <- function(root_dir, modality_label) {
  files <- c(
    collect_metric_files(root_dir, "aggregated_metrics\\.csv$", modality_label),
    collect_metric_files(root_dir, "all_genes_combined_metrics\\.csv$", modality_label)
  )

  if (length(files) == 0) {
    return(NULL)
  }

  tables <- lapply(files, function(meta) {
    dat <- read_metric_table(meta$file)
    dat$Dataset <- meta$dataset
    dat$GeneSet <- if ("GeneSet" %in% names(dat)) dat$GeneSet else meta$gene_set
    dat$Modality <- meta$modality
    dat$SourceFamily <- meta$family
    dat$SourceFile <- meta$file
    dat
  })

  bind_rows(tables)
}

all_gene_metrics_df <- bind_rows(
  bind_gene_metric_tables(args$atac_root, "ATAC-only"),
  bind_gene_metric_tables(args$rna_root, "RNA-only"),
  bind_gene_metric_tables(args$combined_root, "Combined")
)

recompute_summary_from_gene_metrics <- function(gene_metric_df) {
  if (is.null(gene_metric_df) || nrow(gene_metric_df) == 0) {
    return(NULL)
  }

  gene_metric_df %>%
    mutate(
      Split = normalize_split(Split),
      GeneSet = normalize_gene_set(GeneSet),
      Dataset = as.character(Dataset),
      Model = as.character(Model),
      Modality = as.character(Modality)
    ) %>%
    group_by(Dataset, GeneSet, Modality, Model, Split, SourceFamily) %>%
    summarise(
      N_Genes = n_distinct(Gene),
      Median_R2 = median(R2, na.rm = TRUE),
      Median_RMSE = median(RMSE, na.rm = TRUE),
      Median_Spearman = median(Spearman, na.rm = TRUE),
      Mean_R2 = mean(R2, na.rm = TRUE),
      Mean_RMSE = mean(RMSE, na.rm = TRUE),
      Mean_Spearman = mean(Spearman, na.rm = TRUE),
      SD_R2 = sd(R2, na.rm = TRUE),
      SourceFile = first(SourceFile),
      SummarySource = "recomputed_from_gene_metrics",
      .groups = "drop"
    )
}

summary_df_raw <- bind_rows(
  bind_summary_tables(args$atac_root, "ATAC-only"),
  bind_summary_tables(args$rna_root, "RNA-only"),
  bind_summary_tables(args$combined_root, "Combined")
)

summary_df_backfill <- recompute_summary_from_gene_metrics(all_gene_metrics_df)

if (!is.null(summary_df_raw) && nrow(summary_df_raw) > 0) {
  summary_df_raw$SummarySource <- "summary_statistics"
}

summary_df <- bind_rows(summary_df_raw, summary_df_backfill) %>%
  group_by(Dataset, GeneSet, Modality, Model, Split) %>%
  arrange(match(SummarySource, c("summary_statistics", "recomputed_from_gene_metrics"))) %>%
  slice(1) %>%
  ungroup()

if (nrow(summary_df) == 0) {
  stop("No summary tables could be built from summary_statistics.csv or gene-level metrics.")
}

summary_df <- summary_df %>%
  mutate(
    Split = normalize_split(Split),
    GeneSet = normalize_gene_set(GeneSet),
    Dataset = as.character(Dataset),
    Modality = factor(Modality, levels = modality_order),
    Model = build_ordered_factor(Model, preferred_model_order),
    GeneSet = build_ordered_factor(GeneSet, preferred_gene_set_order)
  )

dataset_arg <- parse_csv_list_arg(args$dataset)
gene_set_arg <- parse_csv_list_arg(args$gene_set)
split_target <- normalize_split(args$split)
boxplot_style <- tolower(trimws(as.character(args$boxplot_style)))
if (!boxplot_style %in% c("standard", "template")) {
  stop("--boxplot-style must be one of: standard, template")
}

available_datasets <- sort(unique(summary_df$Dataset))
selected_datasets <- if (identical(dataset_arg, "all")) available_datasets else dataset_arg
missing_datasets <- setdiff(selected_datasets, available_datasets)
if (length(missing_datasets) > 0) {
  stop("Requested dataset(s) not found: ", paste(missing_datasets, collapse = ", "))
}

available_gene_sets <- sort(unique(as.character(summary_df$GeneSet)))
selected_gene_sets <- if (identical(gene_set_arg, "all")) available_gene_sets else gene_set_arg
missing_gene_sets <- setdiff(selected_gene_sets, available_gene_sets)
if (length(missing_gene_sets) > 0) {
  stop("Requested gene set(s) not found: ", paste(missing_gene_sets, collapse = ", "))
}

summary_plot_df <- summary_df %>%
  filter(
    Dataset %in% selected_datasets,
    GeneSet %in% selected_gene_sets,
    Split == split_target
  ) %>%
  mutate(
    Dataset = factor(Dataset, levels = selected_datasets),
    GeneSet = build_ordered_factor(as.character(GeneSet), preferred_gene_set_order)
  )

if (nrow(summary_plot_df) == 0) {
  stop("No summary rows matched the requested dataset / gene set / split filters.")
}

# -----------------------------------------------------------------------------
# Gene-level metrics are only needed when plotting a single dataset.
# -----------------------------------------------------------------------------
single_dataset_mode <- length(selected_datasets) == 1L
gene_metrics_df <- NULL

if (single_dataset_mode) {
  gene_metrics_df <- all_gene_metrics_df

  if (!is.null(gene_metrics_df) && nrow(gene_metrics_df) > 0) {
    gene_metrics_df <- gene_metrics_df %>%
      mutate(
        Split = normalize_split(Split),
        Dataset = as.character(Dataset),
        GeneSet = normalize_gene_set(GeneSet),
        Modality = factor(Modality, levels = modality_order),
        Model = build_ordered_factor(Model, preferred_model_order),
        GeneSet = build_ordered_factor(GeneSet, preferred_gene_set_order)
      ) %>%
      filter(
        Dataset %in% selected_datasets,
        GeneSet %in% selected_gene_sets,
        Split == split_target
      )
  }
}

# -----------------------------------------------------------------------------
# Output directories and export of merged tables
# -----------------------------------------------------------------------------
dataset_label <- if (single_dataset_mode) selected_datasets[[1]] else "all_datasets"
output_dir <- file.path(path.expand(args$output_dir), dataset_label)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

readr::write_csv(summary_plot_df, file.path(output_dir, "summary_metrics_long.csv"))
if (!is.null(gene_metrics_df) && nrow(gene_metrics_df) > 0) {
  readr::write_csv(gene_metrics_df, file.path(output_dir, "gene_level_metrics_long.csv"))
}

# -----------------------------------------------------------------------------
# Plot builders
# -----------------------------------------------------------------------------
make_summary_point_plot <- function(df, metric_key, dataset_name) {
  spec <- metric_specs[[metric_key]]
  y_col <- spec$summary_col

  ggplot(df, aes(x = Model, y = .data[[y_col]], color = Modality)) +
    geom_point(
      size = 3.2,
      position = position_dodge(width = 0.65)
    ) +
    geom_text(
      aes(label = sprintf("%.2f", .data[[y_col]])),
      size = 3.1,
      vjust = -0.9,
      position = position_dodge(width = 0.65),
      show.legend = FALSE
    ) +
    facet_wrap(~GeneSet, nrow = 1) +
    scale_color_manual(values = modality_colors, drop = FALSE) +
    scale_x_discrete(labels = model_label_map, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.16))) +
    labs(
      title = sprintf("%s: %s", dataset_name, metric_key),
      subtitle = sprintf("Summary-level median %s performance (%s split); values shown above points", metric_key, split_target),
      x = NULL,
      y = spec$ylab_summary,
      color = "Modality"
    ) +
    theme_box_template()
}

make_summary_boxplot <- function(df, metric_key) {
  spec <- metric_specs[[metric_key]]
  y_col <- spec$summary_col
  n_datasets <- dplyr::n_distinct(df$Dataset)

  ggplot(df, aes(x = Model, y = .data[[y_col]], fill = Modality)) +
    geom_boxplot(
      outlier.shape = NA,
      width = 0.65,
      linewidth = 0.35,
      alpha = 0.85,
      position = position_dodge(width = 0.75)
    ) +
    geom_point(
      aes(color = Modality),
      size = 1.8,
      alpha = 0.7,
      position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.75)
    ) +
    facet_wrap(~GeneSet, nrow = 1) +
    scale_fill_manual(values = modality_colors, drop = FALSE) +
    scale_color_manual(values = modality_colors, guide = "none", drop = FALSE) +
    scale_x_discrete(labels = model_label_map, drop = FALSE) +
    labs(
      title = sprintf("Across Datasets: %s", metric_key),
      subtitle = sprintf("Boxes summarize dataset-level medians across %d datasets (%s split)", n_datasets, split_target),
      x = NULL,
      y = spec$ylab_summary,
      fill = "Modality"
    ) +
    theme_box_template()
}

make_gene_level_boxplot <- function(df, metric_key, dataset_name) {
  spec <- metric_specs[[metric_key]]
  y_col <- spec$gene_col

  ggplot(df, aes(x = Model, y = .data[[y_col]], fill = Modality)) +
    geom_boxplot(
      outlier.shape = NA,
      width = 0.65,
      linewidth = 0.35,
      alpha = 0.85,
      position = position_dodge(width = 0.75)
    ) +
    stat_summary(
      aes(group = interaction(Model, Modality)),
      fun = median,
      geom = "point",
      shape = 23,
      size = 2.2,
      fill = "white",
      color = "black",
      position = position_dodge(width = 0.75)
    ) +
    facet_wrap(~GeneSet, nrow = 1) +
    scale_fill_manual(values = modality_colors, drop = FALSE) +
    scale_x_discrete(labels = model_label_map, drop = FALSE) +
    labs(
      title = sprintf("%s: %s", dataset_name, metric_key),
      subtitle = sprintf("Per-gene %s distribution (%s split); white diamonds mark medians", metric_key, split_target),
      x = NULL,
      y = spec$ylab_gene,
      fill = "Modality"
    ) +
    theme_box_template()
}

make_modality_specific_boxplot <- function(df, metric_key, modality_name, plot_context, value_col, y_label, boxplot_style) {
  plot_df <- df %>% filter(Modality == modality_name)
  if (nrow(plot_df) == 0) {
    return(NULL)
  }

  if (identical(boxplot_style, "template")) {
    ggplot(plot_df, aes(x = Model, y = .data[[value_col]], fill = Model)) +
      geom_boxplot(
        outlier.shape = NA,
        width = 0.60,
        linewidth = 0.30,
        alpha = 1,
        color = "grey35"
      ) +
      facet_wrap(~GeneSet, nrow = 1) +
      scale_fill_manual(values = model_box_colors, drop = FALSE) +
      scale_x_discrete(labels = model_label_map, drop = FALSE) +
      labs(
        title = sprintf("%s: %s (%s)", plot_context, metric_key, modality_name),
        subtitle = sprintf("Per-gene %s distribution (%s split)", metric_key, split_target),
        x = NULL,
        y = y_label
      ) +
      theme_box_template() +
      theme(legend.position = "none")
  } else {
    ggplot(plot_df, aes(x = Model, y = .data[[value_col]], fill = Model)) +
      geom_boxplot(
        outlier.shape = NA,
        width = 0.60,
        linewidth = 0.35,
        alpha = 0.90
      ) +
      stat_summary(
        fun = median,
        geom = "point",
        shape = 23,
        size = 2.1,
        fill = "white",
        color = "black"
      ) +
      facet_wrap(~GeneSet, nrow = 1) +
      scale_fill_manual(values = model_colors, drop = FALSE) +
      scale_x_discrete(labels = model_label_map, drop = FALSE) +
      labs(
        title = sprintf("%s: %s (%s)", plot_context, metric_key, modality_name),
        subtitle = "Standard modality-specific boxplot; white diamonds mark medians",
        x = NULL,
        y = y_label
      ) +
      theme_box_template() +
      theme(legend.position = "none")
  }
}

make_dataset_metric_heatmap <- function(df, metric_key, dataset_name) {
  spec <- metric_specs[[metric_key]]
  y_col <- spec$summary_col
  heat_df <- df %>%
    filter(Dataset == dataset_name) %>%
    select(Dataset, GeneSet, Modality, Model, all_of(y_col)) %>%
    tidyr::complete(GeneSet, Modality, Model) %>%
    mutate(
      Dataset = dataset_name,
      Label = ifelse(is.na(.data[[y_col]]), "NA", sprintf("%.2f", .data[[y_col]]))
    )

  if (nrow(heat_df) == 0) {
    return(NULL)
  }

  ggplot(heat_df, aes(x = Modality, y = Model, fill = .data[[y_col]])) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = Label), size = 3.3) +
    facet_wrap(~GeneSet, nrow = 1) +
    metric_fill_scale(metric_key, spec$ylab_summary) +
    labs(
      title = sprintf("%s: %s heatmap", dataset_name, metric_key),
      subtitle = sprintf("Median %s values from summary_statistics.csv (%s split)", metric_key, split_target),
      x = NULL,
      y = NULL
    ) +
    theme_box_template() +
    theme(
      axis.text.x = element_text(face = "bold"),
      axis.text.y = element_text(face = "bold")
    )
}

make_all_dataset_metric_heatmap <- function(df, metric_key) {
  spec <- metric_specs[[metric_key]]
  y_col <- spec$summary_col

  heat_df <- df %>%
    select(Dataset, GeneSet, Modality, Model, all_of(y_col)) %>%
    tidyr::complete(Dataset, GeneSet, Modality, Model) %>%
    mutate(Label = ifelse(is.na(.data[[y_col]]), "NA", sprintf("%.2f", .data[[y_col]]))) %>%
    mutate(ModelModality = factor(
      paste(Model, Modality, sep = "\n"),
      levels = as.vector(outer(levels(df$Model), modality_order, paste, sep = "\n"))
    ))

  ggplot(heat_df, aes(x = ModelModality, y = Dataset, fill = .data[[y_col]])) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = Label), size = 2.4) +
    facet_wrap(~GeneSet, nrow = 1) +
    metric_fill_scale(metric_key, spec$ylab_summary) +
    labs(
      title = sprintf("Across Datasets: %s heatmap", metric_key),
      subtitle = sprintf("Rows are datasets; columns are model + modality (%s split)", split_target),
      x = NULL,
      y = NULL
    ) +
    theme_box_template() +
    theme(
      axis.text.x = element_text(size = 8),
      axis.text.y = element_text(size = 9)
    )
}

write_metric_table <- function(df, metric_key, file_path, value_column) {
  out <- df %>%
    select(Dataset, GeneSet, Modality, Model, Split, all_of(value_column), everything())
  readr::write_csv(out, file_path)
}

# -----------------------------------------------------------------------------
# Build figures
# -----------------------------------------------------------------------------
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("Cross-Modality Benchmark Plotting\n")
cat("=", rep("=", 70), "\n", sep = "")
cat(sprintf("Datasets: %s\n", paste(selected_datasets, collapse = ", ")))
cat(sprintf("Gene sets: %s\n", paste(selected_gene_sets, collapse = ", ")))
cat(sprintf("Split: %s\n", split_target))
cat(sprintf("Boxplot style: %s\n", boxplot_style))
cat(sprintf("Output directory: %s\n\n", output_dir))

boxplot_style_suffix <- paste0("_", boxplot_style)

for (metric_key in names(metric_specs)) {
  spec <- metric_specs[[metric_key]]

  if (single_dataset_mode) {
    dataset_name <- selected_datasets[[1]]

    summary_plot <- make_summary_point_plot(summary_plot_df, metric_key, dataset_name)
    save_plot_dual(
      summary_plot,
      file.path(output_dir, sprintf("%s_%s_summary_points", dataset_name, tolower(metric_key))),
      width = 9,
      height = 5.5
    )

    write_metric_table(
      summary_plot_df,
      metric_key,
      file.path(output_dir, sprintf("%s_%s_summary_table.csv", dataset_name, tolower(metric_key))),
      spec$summary_col
    )

    summary_heatmap <- make_dataset_metric_heatmap(summary_plot_df, metric_key, dataset_name)
    if (!is.null(summary_heatmap)) {
      save_plot_dual(
        summary_heatmap,
        file.path(output_dir, sprintf("%s_%s_summary_heatmap", dataset_name, tolower(metric_key))),
        width = 8.5,
        height = 5.8
      )
    }

    if (!is.null(gene_metrics_df) && nrow(gene_metrics_df) > 0 && spec$gene_col %in% names(gene_metrics_df)) {
      gene_plot <- make_gene_level_boxplot(gene_metrics_df, metric_key, dataset_name)
      save_plot_dual(
        gene_plot,
        file.path(output_dir, sprintf("%s_%s_gene_boxplot", dataset_name, tolower(metric_key))),
        width = 10.5,
        height = 6
      )

      write_metric_table(
        gene_metrics_df,
        metric_key,
        file.path(output_dir, sprintf("%s_%s_gene_level_table.csv", dataset_name, tolower(metric_key))),
        spec$gene_col
      )

      for (modality_name in modality_order) {
        modality_plot <- make_modality_specific_boxplot(
          gene_metrics_df,
          metric_key = metric_key,
          modality_name = modality_name,
          plot_context = dataset_name,
          value_col = spec$gene_col,
          y_label = spec$ylab_gene,
          boxplot_style = boxplot_style
        )

        if (!is.null(modality_plot)) {
          save_plot_dual(
            modality_plot,
            file.path(output_dir, sprintf("%s_%s_%s_gene_boxplot",
                                          dataset_name,
                                          gsub("-", "_", tolower(modality_name)),
                                          paste0(tolower(metric_key), boxplot_style_suffix))),
            width = 8.5,
            height = 5.8
          )
        }
      }
    } else {
      warning("Gene-level metrics were not available for metric: ", metric_key)
    }
  } else {
    summary_boxplot <- make_summary_boxplot(summary_plot_df, metric_key)
    save_plot_dual(
      summary_boxplot,
      file.path(output_dir, sprintf("all_datasets_%s_summary_boxplot", tolower(metric_key))),
      width = 11,
      height = 6
    )

    write_metric_table(
      summary_plot_df,
      metric_key,
      file.path(output_dir, sprintf("all_datasets_%s_summary_table.csv", tolower(metric_key))),
      spec$summary_col
    )

    all_dataset_heatmap <- make_all_dataset_metric_heatmap(summary_plot_df, metric_key)
    save_plot_dual(
      all_dataset_heatmap,
      file.path(output_dir, sprintf("all_datasets_%s_summary_heatmap", tolower(metric_key))),
      width = 11,
      height = 6.2
    )

    for (modality_name in modality_order) {
      modality_plot <- make_modality_specific_boxplot(
        summary_plot_df,
        metric_key = metric_key,
        modality_name = modality_name,
        plot_context = "Across datasets",
        value_col = spec$summary_col,
        y_label = spec$ylab_summary,
        boxplot_style = boxplot_style
      )

      if (!is.null(modality_plot)) {
        modality_plot <- modality_plot +
          labs(subtitle = sprintf("Boxplots of dataset-level median %s values (%s split)", metric_key, split_target))

        save_plot_dual(
          modality_plot,
          file.path(output_dir, sprintf("all_datasets_%s_%s_summary_boxplot",
                                        gsub("-", "_", tolower(modality_name)),
                                        paste0(tolower(metric_key), boxplot_style_suffix))),
          width = 9,
          height = 5.8
        )
      }
    }
  }
}

cat("Saved benchmark plots and merged metric tables.\n")
cat("Done.\n")
