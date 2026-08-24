#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

parse_args <- function(args) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    arg <- args[[i]]
    if (!startsWith(arg, "--")) {
      stop("Unexpected positional argument: ", arg, call. = FALSE)
    }
    key <- sub("^--", "", arg)

    if (grepl("=", key, fixed = TRUE)) {
      parts <- strsplit(key, "=", fixed = TRUE)[[1]]
      out[[parts[[1]]]] <- parts[[2]]
      i <- i + 1
      next
    }

    next_is_value <- i < length(args) && !startsWith(args[[i + 1]], "--")
    if (next_is_value) {
      out[[key]] <- args[[i + 1]]
      i <- i + 2
    } else {
      out[[key]] <- "true"
      i <- i + 1
    }
  }
  out
}

csv_split <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character())
  trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

coalesce1 <- function(...) {
  vals <- list(...)
  for (v in vals) {
    if (!is.null(v) && length(v) == 1 && !is.na(v) && nzchar(v)) return(v)
  }
  NULL
}

parse_map <- function(x) {
  vals <- csv_split(x)
  if (length(vals) == 0) return(setNames(character(), character()))
  parts <- strsplit(vals, "=", fixed = TRUE)
  good <- vapply(parts, length, integer(1)) == 2
  if (!all(good)) {
    stop("Map arguments must look like dataset=/path/to/file", call. = FALSE)
  }
  out <- vapply(parts, `[`, character(1), 2)
  names(out) <- vapply(parts, `[`, character(1), 1)
  out
}

normalize_gene_col <- function(df) {
  for (nm in c("Gene", "gene", "TargetGene", "target_gene", "GeneSymbol")) {
    if (nm %in% colnames(df)) {
      colnames(df)[colnames(df) == nm] <- "Gene"
      break
    }
  }
  df
}

read_object <- function(path) {
  if (!file.exists(path)) {
    stop("Object file not found: ", path, call. = FALSE)
  }
  if (grepl("\\.qs$", path, ignore.case = TRUE)) {
    if (!requireNamespace("qs", quietly = TRUE)) {
      stop("Package 'qs' is required to read: ", path, call. = FALSE)
    }
    return(qs::qread(path))
  }
  readRDS(path)
}

find_object_path_from_config <- function(config_path) {
  if (!file.exists(config_path)) {
    warning("Config file not found: ", config_path)
    return(NULL)
  }
  env <- new.env(parent = baseenv())
  sys.source(config_path, envir = env)

  for (nm in c(
    "INPUT_SEURAT_SPLITS",
    "OUTPUT_SEURAT_SPLITS",
    "SEURAT_SPLITS_PATH",
    "INPUT_SEURAT_OBJECT",
    "SEURAT_OBJECT_PATH",
    "INPUT_SEURAT",
    "OUTPUT_SEURAT_OBJECT"
  )) {
    if (exists(nm, envir = env, inherits = FALSE)) {
      val <- get(nm, envir = env, inherits = FALSE)
      if (length(val) == 1 && !is.na(val) && nzchar(val)) return(val)
    }
  }
  NULL
}

get_assay_data_safe <- function(obj, assay_name, slot_name = "data") {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) return(NULL)
  assay <- obj[[assay_name]]
  tryCatch(
    SeuratObject::GetAssayData(assay, slot = slot_name),
    error = function(...) SeuratObject::GetAssayData(assay, layer = slot_name)
  )
}

choose_assay <- function(obj, candidates) {
  assay_names <- tryCatch(names(obj@assays), error = function(...) character())
  if (length(assay_names) == 0) return(NULL)
  for (nm in candidates) {
    if (nm %in% assay_names) return(nm)
  }
  assay_names[[1]]
}

first_existing_col <- function(df, candidates) {
  hits <- candidates[candidates %in% colnames(df)]
  if (length(hits) == 0) return(NULL)
  hits[[1]]
}

safe_theme <- theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "grey95"),
    plot.title = element_text(face = "bold")
  )

args <- parse_args(commandArgs(trailingOnly = TRUE))

benchmark_root <- coalesce1(
  args[["benchmark-root"]],
  args[["benchmark_root"]],
  file.path(getwd(), "outputs", "e85_multimodal_exploration")
)

output_dir <- coalesce1(
  args[["output-dir"]],
  args[["output_dir"]],
  file.path(benchmark_root, "e85_multimodal_exploration")
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

datasets <- csv_split(coalesce1(
  args[["datasets"]],
  "E8.5_rep1,E8.5_rep2,E8.5_CRISPR_T_WT,E8.5_CRISPR_T_KO"
))

models <- csv_split(coalesce1(
  args[["models"]],
  "RandomForest,DeepNN"
))

gene_set <- coalesce1(args[["gene-set"]], args[["gene_set"]], "HVG")
config_map <- parse_map(coalesce1(args[["config-map"]], args[["config_map"]], ""))
object_map <- parse_map(coalesce1(args[["object-map"]], args[["object_map"]], ""))
lineage_reference <- coalesce1(args[["lineage-reference"]], args[["lineage_reference"]], datasets[[1]])
lineage_column_override <- coalesce1(args[["lineage-column"]], args[["lineage_column"]])
consensus_min <- as.integer(coalesce1(args[["consensus-min"]], args[["consensus_min"]], "3"))
top_n_genes <- as.integer(coalesce1(args[["top-n-genes"]], args[["top_n_genes"]], "40"))

summary_file <- file.path(benchmark_root, "all_datasets", "summary_metrics_long.csv")
if (!file.exists(summary_file)) {
  stop("Could not find summary file: ", summary_file, call. = FALSE)
}

summary_df <- read.csv(summary_file, stringsAsFactors = FALSE)
summary_df <- summary_df %>%
  filter(
    Split == "Test",
    Dataset %in% datasets,
    GeneSet == gene_set,
    Model %in% models,
    Modality %in% c("RNA-only", "Combined")
  ) %>%
  mutate(ModalityKey = recode(Modality, "RNA-only" = "RNA_only", "Combined" = "Combined"))

summary_base <- summary_df %>%
  select(Dataset, Model, Modality, Median_R2, Median_Spearman, Median_RMSE)

summary_rna <- summary_base %>%
  filter(Modality == "RNA-only") %>%
  transmute(
    Dataset, Model,
    RNA_Median_R2 = Median_R2,
    RNA_Median_Spearman = Median_Spearman,
    RNA_Median_RMSE = Median_RMSE
  )

summary_comb <- summary_base %>%
  filter(Modality == "Combined") %>%
  transmute(
    Dataset, Model,
    Combined_Median_R2 = Median_R2,
    Combined_Median_Spearman = Median_Spearman,
    Combined_Median_RMSE = Median_RMSE
  )

summary_delta <- inner_join(
  summary_rna,
  summary_comb,
  by = c("Dataset", "Model")
) %>%
  mutate(
    R2_delta = Combined_Median_R2 - RNA_Median_R2,
    Spearman_delta = Combined_Median_Spearman - RNA_Median_Spearman,
    RMSE_improvement = RNA_Median_RMSE - Combined_Median_RMSE
  ) %>%
  arrange(factor(Dataset, levels = datasets), factor(Model, levels = models))


write.csv(
  summary_delta,
  file.path(output_dir, "hvg_combined_minus_rna_summary_deltas.csv"),
  row.names = FALSE
)

plot_df <- bind_rows(
  summary_delta %>% transmute(Dataset, Model, Metric = "R2", Delta = R2_delta),
  summary_delta %>% transmute(Dataset, Model, Metric = "Spearman", Delta = Spearman_delta),
  summary_delta %>% transmute(Dataset, Model, Metric = "RMSE improvement", Delta = RMSE_improvement)
)

mx <- max(abs(plot_df$Delta), na.rm = TRUE)
if (!is.finite(mx) || mx == 0) mx <- 1

p_summary <- ggplot(plot_df, aes(Model, Dataset, fill = Delta)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.02f", Delta)), size = 3) +
  scale_fill_gradient2(
    low = "#3b4cc0",
    mid = "white",
    high = "#b40426",
    midpoint = 0,
    limits = c(-mx, mx)
  ) +
  facet_wrap(~ Metric, ncol = 3) +
  labs(
    title = "Combined minus RNA-only deltas for HVG test performance",
    subtitle = "Positive values mean Combined improved over RNA-only",
    x = NULL,
    y = NULL
  ) +
  safe_theme +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(
  file.path(output_dir, "hvg_combined_minus_rna_summary_delta_heatmap.png"),
  p_summary,
  width = 12,
  height = 5.5,
  dpi = 300
)

gene_tables <- list()

for (ds in datasets) {
  gp <- file.path(benchmark_root, ds, "gene_level_metrics_long.csv")
  if (!file.exists(gp)) next

  g <- read.csv(gp, stringsAsFactors = FALSE)
  g <- normalize_gene_col(g)

  need <- c("Gene", "Split", "GeneSet", "Model", "Modality", "R2", "Spearman", "RMSE")
  if (!all(need %in% colnames(g))) next

  rna_tbl <- g %>%
  filter(Modality == "RNA-only") %>%
  transmute(
    Dataset = ds,
    Gene,
    Model,
    RNA_R2 = R2,
    RNA_Spearman = Spearman,
    RNA_RMSE = RMSE
  )

comb_tbl <- g %>%
  filter(Modality == "Combined") %>%
  transmute(
    Dataset = ds,
    Gene,
    Model,
    Combined_R2 = R2,
    Combined_Spearman = Spearman,
    Combined_RMSE = RMSE
  )

gd <- inner_join(
  rna_tbl,
  comb_tbl,
  by = c("Dataset", "Gene", "Model")
) %>%
  mutate(
    R2_delta = Combined_R2 - RNA_R2,
    Spearman_delta = Combined_Spearman - RNA_Spearman,
    RMSE_improvement = RNA_RMSE - Combined_RMSE
  ) %>%
  relocate(Dataset, Gene, Model)
  gene_tables[[ds]] <- gd
}

message(ds, ": RNA rows = ", nrow(rna_tbl),
        ", Combined rows = ", nrow(comb_tbl),
        ", matched rows = ", nrow(gd))

if (length(gene_tables) == 0) {
  stop("No gene-level E8.5 tables found under benchmark root.", call. = FALSE)
}

gene_deltas <- bind_rows(gene_tables) %>%
  arrange(factor(Dataset, levels = datasets), factor(Model, levels = models), desc(Spearman_delta))

write.csv(
  gene_deltas,
  file.path(output_dir, "hvg_gene_level_combined_minus_rna_deltas.csv"),
  row.names = FALSE
)

gene_summary <- gene_deltas %>%
  group_by(Dataset, Model) %>%
  summarise(
    n_genes = n(),
    n_spearman_up = sum(Spearman_delta > 0, na.rm = TRUE),
    pct_spearman_up = 100 * mean(Spearman_delta > 0, na.rm = TRUE),
    median_spearman_delta = median(Spearman_delta, na.rm = TRUE),
    n_r2_up = sum(R2_delta > 0, na.rm = TRUE),
    pct_r2_up = 100 * mean(R2_delta > 0, na.rm = TRUE),
    median_r2_delta = median(R2_delta, na.rm = TRUE),
    n_rmse_up = sum(RMSE_improvement > 0, na.rm = TRUE),
    pct_rmse_up = 100 * mean(RMSE_improvement > 0, na.rm = TRUE),
    median_rmse_improvement = median(RMSE_improvement, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  gene_summary,
  file.path(output_dir, "hvg_gene_level_delta_summary.csv"),
  row.names = FALSE
)

for (ds in datasets) {
  for (model in models) {
    sub <- gene_deltas %>%
      filter(Dataset == ds, Model == model) %>%
      arrange(desc(Spearman_delta), desc(R2_delta), desc(RMSE_improvement))

    write.csv(sub, file.path(output_dir, paste0(ds, "_", model, "_gene_deltas.csv")), row.names = FALSE)
    write.csv(head(sub, 50), file.path(output_dir, paste0(ds, "_", model, "_top_50_improved_genes.csv")), row.names = FALSE)
    write.csv(head(arrange(sub, Spearman_delta, R2_delta, RMSE_improvement), 50),
              file.path(output_dir, paste0(ds, "_", model, "_top_50_worsened_genes.csv")),
              row.names = FALSE)
  }
}

bar_df <- gene_summary %>%
  select(Dataset, Model, pct_spearman_up, median_spearman_delta) %>%
  pivot_longer(
    cols = c(pct_spearman_up, median_spearman_delta),
    names_to = "Statistic",
    values_to = "Value"
  ) %>%
  mutate(
    Statistic = recode(
      Statistic,
      pct_spearman_up = "Percent of genes improved",
      median_spearman_delta = "Median gene-level Spearman delta"
    )
  )

p_gene <- ggplot(bar_df, aes(Dataset, Value, fill = Model)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ Statistic, scales = "free_y") +
  scale_fill_manual(values = c(RandomForest = "#D55E00", DeepNN = "#CC79A7")) +
  labs(
    title = "HVG gene-level Combined gains at E8.5",
    subtitle = "RandomForest and DeepNN only",
    x = NULL,
    y = NULL
  ) +
  safe_theme +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1),
    legend.position = "top"
  )

ggsave(
  file.path(output_dir, "hvg_gene_level_spearman_delta_summary.png"),
  p_gene,
  width = 11,
  height = 5.5,
  dpi = 300
)

consensus <- gene_deltas %>%
  filter(Spearman_delta > 0) %>%
  group_by(Model, Gene) %>%
  summarise(
    n_datasets = n_distinct(Dataset),
    datasets = paste(sort(unique(Dataset)), collapse = ","),
    mean_spearman_delta = mean(Spearman_delta, na.rm = TRUE),
    median_spearman_delta = median(Spearman_delta, na.rm = TRUE),
    mean_r2_delta = mean(R2_delta, na.rm = TRUE),
    mean_rmse_improvement = mean(RMSE_improvement, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(n_datasets >= consensus_min) %>%
  arrange(Model, desc(n_datasets), desc(mean_spearman_delta), desc(mean_r2_delta))

write.csv(
  consensus,
  file.path(output_dir, "hvg_consensus_improved_genes.csv"),
  row.names = FALSE
)

for (model in models) {
  sets <- lapply(datasets, function(ds) {
    unique((gene_deltas %>% filter(Dataset == ds, Model == model, Spearman_delta > 0))$Gene)
  })
  names(sets) <- datasets

  overlap <- expand.grid(Dataset1 = datasets, Dataset2 = datasets, stringsAsFactors = FALSE) %>%
    rowwise() %>%
    mutate(
      Jaccard = {
        a <- sets[[Dataset1]]
        b <- sets[[Dataset2]]
        if (length(union(a, b)) == 0) NA_real_ else length(intersect(a, b)) / length(union(a, b))
      }
    ) %>%
    ungroup()

  p_overlap <- ggplot(overlap, aes(Dataset2, Dataset1, fill = Jaccard)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.02f", Jaccard)), size = 3) +
    scale_fill_gradientn(colors = hcl.colors(12, "viridis"), limits = c(0, 1)) +
    labs(
      title = paste("Overlap of HVG genes improved in Combined:", model),
      subtitle = "Jaccard index based on positive Spearman deltas",
      x = NULL,
      y = NULL
    ) +
    safe_theme +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))

  ggsave(
    file.path(output_dir, paste0("hvg_", model, "_improved_gene_overlap.png")),
    p_overlap,
    width = 6.5,
    height = 5.5,
    dpi = 300
  )
}

qc_datasets <- intersect(datasets, c("E8.5_CRISPR_T_WT", "E8.5_CRISPR_T_KO"))
objs <- list()
qc_long <- list()
qc_sum <- list()

for (ds in qc_datasets) {
  op <- NULL
  if (ds %in% names(object_map)) op <- object_map[[ds]]
  if (is.null(op) && ds %in% names(config_map)) op <- find_object_path_from_config(config_map[[ds]])
  if (is.null(op) || !file.exists(op)) next

  obj <- read_object(op)
  objs[[ds]] <- obj
  meta <- obj[[]]

  use <- intersect(
    c("nCount_ATAC", "nFeature_ATAC", "pct_reads_in_peaks", "TSS.enrichment",
      "nucleosome_signal", "blacklist_ratio", "peak_region_fragments",
      "passed_filters", "FRiP"),
    colnames(meta)
  )
  if (length(use) == 0) next

  ql <- meta %>%
    select(all_of(use)) %>%
    mutate(Cell = rownames(meta), Dataset = ds) %>%
    pivot_longer(cols = all_of(use), names_to = "Metric", values_to = "Value") %>%
    filter(is.finite(Value))

  qs <- ql %>%
    group_by(Dataset, Metric) %>%
    summarise(
      n_cells = n(),
      median = median(Value),
      mean = mean(Value),
      p25 = quantile(Value, 0.25),
      p75 = quantile(Value, 0.75),
      .groups = "drop"
    )

  qc_long[[ds]] <- ql
  qc_sum[[ds]] <- qs
}

qc_sum_df <- NULL
if (length(qc_sum) > 0) {
  qc_sum_df <- bind_rows(qc_sum)
  write.csv(qc_sum_df, file.path(output_dir, "wt_ko_atac_qc_summary.csv"), row.names = FALSE)

  qc_long_df <- bind_rows(qc_long)
  p_qc <- ggplot(qc_long_df, aes(Dataset, Value, fill = Dataset)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.6) +
    geom_jitter(size = 0.2, alpha = 0.05, width = 0.18, color = "black") +
    facet_wrap(~ Metric, scales = "free_y") +
    scale_fill_manual(values = c(E8.5_CRISPR_T_WT = "#56B4E9", E8.5_CRISPR_T_KO = "#E69F00")) +
    labs(
      title = "WT versus KO ATAC QC comparison",
      subtitle = "All available ATAC-side QC metrics from the split Seurat objects",
      x = NULL,
      y = NULL
    ) +
    safe_theme +
    theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "none")

  ggsave(
    file.path(output_dir, "wt_ko_atac_qc_boxplots.png"),
    p_qc,
    width = 12,
    height = 7,
    dpi = 300
  )
}

ref_obj <- NULL
if (lineage_reference %in% names(objs)) ref_obj <- objs[[lineage_reference]]
if (is.null(ref_obj) && lineage_reference %in% names(object_map) && file.exists(object_map[[lineage_reference]])) {
  ref_obj <- read_object(object_map[[lineage_reference]])
}
if (is.null(ref_obj) && lineage_reference %in% names(config_map)) {
  rp <- find_object_path_from_config(config_map[[lineage_reference]])
  if (!is.null(rp) && file.exists(rp)) ref_obj <- read_object(rp)
}

if (!is.null(ref_obj) && requireNamespace("SeuratObject", quietly = TRUE)) {
  meta <- ref_obj[[]]
  lineage_col <- first_existing_col(meta, c(
    lineage_column_override,
    "cell_type", "celltype", "CellType", "annotation", "Annotation",
    "predicted_celltype", "predicted_cell_type", "lineage", "Lineage",
    "manual_annotation", "cell_type_broad", "state",
    "cluster_annotation", "seurat_clusters"
  ))
  assay_name <- choose_assay(ref_obj, c("RNA", "SCT"))

  if (!is.null(lineage_col) && !is.null(assay_name)) {
    expr <- get_assay_data_safe(ref_obj, assay_name, "data")

    for (model in models) {
      genes <- consensus %>%
        filter(Model == model) %>%
        arrange(desc(n_datasets), desc(mean_spearman_delta), desc(mean_r2_delta)) %>%
        head(top_n_genes) %>%
        pull(Gene)

      genes <- intersect(genes, rownames(expr))
      if (length(genes) == 0) next

      lv <- as.character(meta[[lineage_col]])
      keep <- !is.na(lv) & nzchar(lv)
      lv <- lv[keep]
      expr_sub <- expr[genes, keep, drop = FALSE]
      levs <- sort(unique(lv))

      means <- sapply(levs, function(lab) {
        cells <- which(lv == lab)
        if (length(cells) == 1) {
          as.numeric(expr_sub[, cells])
        } else {
          rowMeans(as.matrix(expr_sub[, cells, drop = FALSE]))
        }
      })

      if (is.vector(means)) {
        means <- matrix(means, ncol = 1)
        rownames(means) <- genes
        colnames(means) <- levs[[1]]
      } else {
        rownames(means) <- genes
        colnames(means) <- levs
      }

      z <- t(scale(t(means)))
      z[is.na(z)] <- 0

      long <- as.data.frame(as.table(z), stringsAsFactors = FALSE)
      colnames(long) <- c("Gene", "Lineage", "Z")

      p_lineage <- ggplot(long, aes(Lineage, Gene, fill = Z)) +
        geom_tile(color = "white", linewidth = 0.2) +
        scale_fill_gradient2(low = "#3b4cc0", mid = "white", high = "#b40426", midpoint = 0) +
        labs(
          title = paste0(lineage_reference, ": lineage bias of Combined-improved genes (", model, ")"),
          subtitle = paste("Grouped by", lineage_col, "using RNA assay", assay_name),
          x = NULL,
          y = NULL
        ) +
        safe_theme +
        theme(axis.text.x = element_text(angle = 35, hjust = 1))

      ggsave(
        file.path(output_dir, paste0("lineage_heatmap_", lineage_reference, "_", model, ".png")),
        p_lineage,
        width = max(7, 0.25 * length(levs) + 4),
        height = max(6, 0.12 * length(genes) + 2.5),
        dpi = 300
      )
    }
  }
}

notes <- c(
  "E8.5 multimodal exploration summary",
  "===================================",
  "",
  "Dataset-level HVG deltas:",
  capture.output(print(summary_delta, row.names = FALSE)),
  "",
  "Gene-level HVG delta summary:",
  capture.output(print(gene_summary, row.names = FALSE)),
  "",
  "Consensus improved genes:",
  capture.output(print(consensus, row.names = FALSE))
)

if (!is.null(qc_sum_df) && nrow(qc_sum_df) > 0) {
  notes <- c(
    notes,
    "",
    "WT versus KO ATAC QC summary:",
    capture.output(print(qc_sum_df, row.names = FALSE))
  )
}

writeLines(notes, con = file.path(output_dir, "analysis_notes.txt"))

message("E8.5 exploration complete.")
message("Outputs written to: ", output_dir)
