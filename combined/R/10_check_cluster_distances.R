#!/usr/bin/env Rscript
# ============================================================================
# Step_100: Check Real vs Predicted Metacell Cluster Distances
# ============================================================================
#
# Consumes the Seurat objects created by 09_metacell_dim_red.R and compares:
#   - normalized intra-cluster and inter-cluster UMAP distances
#   - adjusted Rand index between predicted clusters and real-cluster labels
#
# This is a post hoc QC/plotting step. It does not modify model outputs.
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
Check Metacell Cluster Distances

Usage:
  Rscript 10_check_cluster_distances.R [options]

Options:
  --config PATH          Dataset config.R. Defaults to SCMULTIPREDICT_CONFIG.
  --backend BACKEND      deepnn, random_forest, rf, nn. Defaults to deepnn.
  --gene-set SET         HVG, Random_genes, or both. Defaults from MODEL_GENE_SET.
  --input-dir PATH       Step 09 output directory. Defaults from config/backend/gene set.
  --output-dir PATH      Output directory. Defaults to INPUT_DIR/cluster_distances.
  --ari-permutations N   Random ARI permutations. Default: 100.
  --seed N               Random seed for ARI permutations. Default: 123.
  --help                 Show this help.

Examples:
  Rscript combined/R/10_check_cluster_distances.R --config /path/config.R --backend deepnn --gene-set HVG
  Rscript combined/R/10_check_cluster_distances.R --input-dir /path/to/metacell_dim_red/DeepNN/HVG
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
    ari_permutations = 100L,
    seed = 123L,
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
    } else if (arg == "--ari-permutations") {
      opts$ari_permutations <- as.integer(need_value(args, i, arg))
      i <- i + 2L
    } else if (arg == "--seed") {
      opts$seed <- as.integer(need_value(args, i, arg))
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
  file.path(input_dir, "cluster_distances")
}

get_umap_embeddings <- function(seurat_object) {
  if (!"umap" %in% names(seurat_object@reductions)) {
    stop("The Seurat object has no 'umap' reduction. Run 09_metacell_dim_red.R first.")
  }
  embeddings <- seurat_object[["umap"]]@cell.embeddings
  if (nrow(embeddings) < 3 || ncol(embeddings) < 2) {
    stop("UMAP embeddings must contain at least 3 cells and 2 dimensions.")
  }
  embeddings
}

ensure_real_clusters <- function(seurat_object, object_label) {
  if (!"real_clusters" %in% colnames(seurat_object@meta.data)) {
    if (!"seurat_clusters" %in% colnames(seurat_object@meta.data)) {
      stop(object_label, " object has neither real_clusters nor seurat_clusters metadata.")
    }
    seurat_object@meta.data$real_clusters <- seurat_object@meta.data$seurat_clusters
  }
  seurat_object
}

get_cluster_distances <- function(seurat_object, object_label) {
  seurat_object <- ensure_real_clusters(seurat_object, object_label)
  meta <- seurat_object@meta.data
  umap <- get_umap_embeddings(seurat_object)
  meta <- cbind(meta, umap[rownames(meta), , drop = FALSE])

  distances <- as.matrix(stats::dist(umap))
  max_distance <- max(distances, na.rm = TRUE)
  if (!is.finite(max_distance) || max_distance <= 0) {
    stop("Could not normalize UMAP distances for ", object_label, ".")
  }
  distances <- distances / max_distance

  cluster_ids <- sort(unique(as.character(meta$real_clusters)))
  cluster_distances <- list()

  for (cluster_id in cluster_ids) {
    cluster_cells <- rownames(meta)[as.character(meta$real_clusters) == cluster_id]
    noncluster_cells <- rownames(meta)[as.character(meta$real_clusters) != cluster_id]

    intra <- numeric(0)
    if (length(cluster_cells) >= 2) {
      intra_matrix <- distances[cluster_cells, cluster_cells, drop = FALSE]
      intra <- intra_matrix[lower.tri(intra_matrix, diag = FALSE)]
    }

    inter <- numeric(0)
    if (length(cluster_cells) > 0 && length(noncluster_cells) > 0) {
      inter <- as.numeric(distances[cluster_cells, noncluster_cells, drop = FALSE])
    }

    cluster_distances[[paste0(cluster_id, "-Intra")]] <- intra
    cluster_distances[[paste0(cluster_id, "-Inter")]] <- inter
  }

  cluster_distances
}

summarize_distances <- function(distance_list, source_label) {
  rows <- lapply(names(distance_list), function(name) {
    values <- distance_list[[name]]
    parts <- strsplit(name, "-", fixed = TRUE)[[1L]]
    data.frame(
      Source = source_label,
      Cluster = parts[[1L]],
      DistanceType = parts[[2L]],
      N = length(values),
      Mean = if (length(values) > 0) mean(values, na.rm = TRUE) else NA_real_,
      Median = if (length(values) > 0) stats::median(values, na.rm = TRUE) else NA_real_,
      SD = if (length(values) > 1) stats::sd(values, na.rm = TRUE) else NA_real_,
      Min = if (length(values) > 0) min(values, na.rm = TRUE) else NA_real_,
      Max = if (length(values) > 0) max(values, na.rm = TRUE) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

merge_distance_lists <- function(real_distances, predicted_distances) {
  merged <- list()
  real_names <- names(real_distances)
  predicted_names <- names(predicted_distances)
  common_base_names <- intersect(real_names, predicted_names)

  for (base_name in real_names[real_names %in% common_base_names]) {
    real_label <- paste0(base_name, "-R")
    predicted_label <- paste0(base_name, "-P")
    merged[[real_label]] <- real_distances[[base_name]]
    merged[[predicted_label]] <- predicted_distances[[base_name]]
  }

  merged
}

parse_cluster_distance_group_info <- function(group_names) {
  distance_type <- sub("^.*-(Intra|Inter)-[RP]$", "\\1", group_names)
  source_label <- sub("^.*-([RP])$", "\\1", group_names)
  cluster_id <- sub("-(Intra|Inter)-[RP]$", "", group_names)

  valid <- distance_type %in% c("Intra", "Inter") &
    source_label %in% c("R", "P") &
    nzchar(cluster_id)
  if (!all(valid)) {
    stop("Cluster-distance group names must look like '<cluster>-Intra-R' or '<cluster>-Inter-P'.")
  }

  data.frame(
    Name = group_names,
    Position = seq_along(group_names),
    Cluster = cluster_id,
    DistanceType = distance_type,
    Source = source_label,
    stringsAsFactors = FALSE
  )
}

order_cluster_distance_groups <- function(distance_list) {
  group_info <- parse_cluster_distance_group_info(names(distance_list))
  cluster_ids <- unique(group_info$Cluster)
  ordered_names <- unlist(lapply(cluster_ids, function(cluster_id) {
    paste(
      cluster_id,
      rep(c("Intra", "Inter"), each = 2L),
      rep(c("R", "P"), times = 2L),
      sep = "-"
    )
  }), use.names = FALSE)

  distance_list[ordered_names[ordered_names %in% names(distance_list)]]
}

draw_cluster_distance_axis <- function(plot_info, x_label_cex) {
  graphics::axis(1, at = plot_info$Position, labels = FALSE)

  usr <- graphics::par("usr")
  y_range <- diff(usr[3:4])
  y_rp <- usr[3] - 0.055 * y_range
  y_group <- usr[3] - 0.145 * y_range
  y_cluster <- usr[3] - 0.295 * y_range
  old_xpd <- graphics::par(xpd = NA)
  on.exit(graphics::par(xpd = old_xpd), add = TRUE)

  graphics::text(plot_info$Position, y_rp, plot_info$Source, cex = x_label_cex)

  draw_bracket <- function(x_left, x_right, y, cap_height = 0.025) {
    graphics::segments(x_left, y + cap_height, x_left, y, lwd = 1.2)
    graphics::segments(x_left, y, x_right, y, lwd = 1.2)
    graphics::segments(x_right, y, x_right, y + cap_height, lwd = 1.2)
  }

  for (cluster_id in unique(plot_info$Cluster)) {
    cluster_rows <- plot_info[plot_info$Cluster == cluster_id, , drop = FALSE]

    intra_positions <- cluster_rows$Position[cluster_rows$DistanceType == "Intra"]
    if (length(intra_positions) > 0) {
      draw_bracket(min(intra_positions) - 0.38, max(intra_positions) + 0.38, y_group)
      graphics::text(mean(range(intra_positions)), y_group - 0.055 * y_range, "Intra", cex = x_label_cex)
    }

    inter_positions <- cluster_rows$Position[cluster_rows$DistanceType == "Inter"]
    if (length(inter_positions) > 0) {
      draw_bracket(min(inter_positions) - 0.38, max(inter_positions) + 0.38, y_group)
      graphics::text(mean(range(inter_positions)), y_group - 0.055 * y_range, "Inter", cex = x_label_cex)
    }

    cluster_positions <- cluster_rows$Position
    draw_bracket(min(cluster_positions) - 0.45, max(cluster_positions) + 0.45, y_cluster)
    graphics::text(
      mean(range(cluster_positions)),
      y_cluster - 0.04 * y_range,
      paste("Cluster", cluster_id),
      cex = x_label_cex
    )
  }
}

plot_cluster_distances <- function(merged_distances, output_dir) {
  plot_values <- merged_distances[vapply(merged_distances, length, integer(1)) > 0L]
  if (length(plot_values) == 0) {
    warning("No non-empty cluster-distance groups available for plotting.")
    return(invisible(FALSE))
  }

  plot_values <- order_cluster_distance_groups(plot_values)
  plot_info <- parse_cluster_distance_group_info(names(plot_values))
  cluster_ids <- unique(plot_info$Cluster)
  cluster_colors <- grDevices::hcl.colors(length(cluster_ids), palette = "Dark 3")
  names(cluster_colors) <- cluster_ids
  box_colors <- cluster_colors[plot_info$Cluster]
  x_label_cex <- if (length(cluster_ids) <= 6L) 2.0 else if (length(cluster_ids) <= 10L) 1.5 else 1.2
  main_cex <- if (length(cluster_ids) <= 6L) 2.2 else if (length(cluster_ids) <= 10L) 1.8 else 1.5
  axis_cex <- if (length(cluster_ids) <= 6L) 1.9 else if (length(cluster_ids) <= 10L) 1.5 else 1.2
  plot_width <- max(16, length(cluster_ids) * 2.4)
  plot_height <- 8

  plot_one <- function() {
    title <- "Pairwise distances between the cells within and outside of the clusters"
    if (requireNamespace("vioplot", quietly = TRUE)) {
      vioplot::vioplot(
        plot_values,
        col = box_colors,
        main = title,
        names = rep("", length(plot_values)),
        xaxt = "n",
        ylim = c(0, 1),
        cex.main = main_cex,
        cex.axis = axis_cex,
        lwd = 1.3,
        rectCol = "black",
        lineCol = "black"
      )
    } else {
      graphics::boxplot(
        plot_values,
        col = box_colors,
        main = title,
        names = rep("", length(plot_values)),
        xaxt = "n",
        ylim = c(0, 1),
        outline = FALSE,
        cex.main = main_cex,
        cex.axis = axis_cex
      )
    }

    draw_cluster_distance_axis(plot_info, x_label_cex)
  }

  grDevices::pdf(file.path(output_dir, "Vioplot.Cluster_Distances.pdf"), width = plot_width, height = plot_height)
  old_par <- graphics::par(mar = c(11.5, 5.5, 4.8, 1), mgp = c(3.6, 1.2, 0))
  on.exit(graphics::par(old_par), add = TRUE)
  plot_one()
  grDevices::dev.off()

  grDevices::png(
    file.path(output_dir, "Vioplot.Cluster_Distances.png"),
    width = plot_width * 180,
    height = plot_height * 180,
    res = 180
  )
  old_par <- graphics::par(mar = c(11.5, 5.5, 4.8, 1), mgp = c(3.6, 1.2, 0))
  plot_one()
  graphics::par(old_par)
  grDevices::dev.off()

  invisible(TRUE)
}

adjusted_rand_index <- function(labels_a, labels_b) {
  labels_a <- as.factor(labels_a)
  labels_b <- as.factor(labels_b)
  if (length(labels_a) != length(labels_b)) stop("ARI label vectors have different lengths.")

  contingency <- table(labels_a, labels_b)
  choose2 <- function(x) x * (x - 1) / 2

  sum_comb <- sum(choose2(contingency))
  row_comb <- sum(choose2(rowSums(contingency)))
  col_comb <- sum(choose2(colSums(contingency)))
  total_comb <- choose2(sum(contingency))

  expected <- row_comb * col_comb / total_comb
  max_index <- (row_comb + col_comb) / 2
  denom <- max_index - expected
  if (!is.finite(denom) || denom == 0) return(0)

  (sum_comb - expected) / denom
}

compute_ari <- function(predicted_object, n_permutations, seed) {
  predicted_object <- ensure_real_clusters(predicted_object, "predicted")
  meta <- predicted_object@meta.data
  if (!"seurat_clusters" %in% colnames(meta)) {
    stop("Predicted object is missing seurat_clusters metadata.")
  }

  observed <- adjusted_rand_index(meta$real_clusters, meta$seurat_clusters)

  set.seed(seed)
  random_ari <- numeric(max(0L, as.integer(n_permutations)))
  if (length(random_ari) > 0) {
    for (i in seq_along(random_ari)) {
      random_ari[[i]] <- adjusted_rand_index(meta$real_clusters, sample(meta$seurat_clusters))
    }
  }

  list(observed = observed, random = random_ari)
}

plot_ari <- function(ari_result, output_dir) {
  observed <- ari_result$observed
  random_ari <- ari_result$random
  title <- paste0("Clustering comparison - ARI: ", round(observed, 3))

  ari_summary <- data.frame(
    ObservedARI = observed,
    RandomMean = if (length(random_ari) > 0) mean(random_ari) else NA_real_,
    RandomMedian = if (length(random_ari) > 0) stats::median(random_ari) else NA_real_,
    RandomSD = if (length(random_ari) > 1) stats::sd(random_ari) else NA_real_,
    NPermutations = length(random_ari)
  )
  utils::write.csv(ari_summary, file.path(output_dir, "ari_summary.csv"), row.names = FALSE)
  if (length(random_ari) > 0) {
    utils::write.csv(
      data.frame(RandomARI = random_ari),
      file.path(output_dir, "ari_random_permutations.csv"),
      row.names = FALSE
    )
  }

  if (length(random_ari) > 0) {
    grDevices::pdf(file.path(output_dir, "Histogram.ARI.pdf"), width = 6, height = 6)
    graphics::hist(
      random_ari,
      xlim = range(c(0, 0.6, random_ari, observed), na.rm = TRUE),
      breaks = 10,
      main = title,
      xlab = "Adjusted Rand index"
    )
    graphics::abline(v = mean(random_ari), col = "black")
    graphics::abline(v = observed, col = "red")
    grDevices::dev.off()

    grDevices::png(file.path(output_dir, "Histogram.ARI.png"), width = 1200, height = 1200, res = 180)
    graphics::hist(
      random_ari,
      xlim = range(c(0, 0.6, random_ari, observed), na.rm = TRUE),
      breaks = 10,
      main = title,
      xlab = "Adjusted Rand index"
    )
    graphics::abline(v = mean(random_ari), col = "black")
    graphics::abline(v = observed, col = "red")
    grDevices::dev.off()

    grDevices::pdf(file.path(output_dir, "Vioplot.ARI.pdf"), width = 6, height = 6)
    if (requireNamespace("vioplot", quietly = TRUE)) {
      vioplot::vioplot(random_ari, main = title, ylim = range(c(0, 0.6, random_ari, observed), na.rm = TRUE),
                       ylab = "Adjusted Rand index")
    } else {
      graphics::boxplot(random_ari, main = title, ylim = range(c(0, 0.6, random_ari, observed), na.rm = TRUE),
                        ylab = "Adjusted Rand index", outline = FALSE)
    }
    graphics::abline(h = observed, col = "red")
    grDevices::dev.off()

    grDevices::png(file.path(output_dir, "Vioplot.ARI.png"), width = 1200, height = 1200, res = 180)
    if (requireNamespace("vioplot", quietly = TRUE)) {
      vioplot::vioplot(random_ari, main = title, ylim = range(c(0, 0.6, random_ari, observed), na.rm = TRUE),
                       ylab = "Adjusted Rand index")
    } else {
      graphics::boxplot(random_ari, main = title, ylim = range(c(0, 0.6, random_ari, observed), na.rm = TRUE),
                        ylab = "Adjusted Rand index", outline = FALSE)
    }
    graphics::abline(h = observed, col = "red")
    grDevices::dev.off()
  }

  ari_summary
}

process_gene_set <- function(input_dir, output_dir, gene_set_name, backend_dir, ari_permutations, seed) {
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
  real_object <- ensure_real_clusters(real_object, "real")
  predicted_object <- ensure_real_clusters(predicted_object, "predicted")

  real_distances <- get_cluster_distances(real_object, "real")
  predicted_distances <- get_cluster_distances(predicted_object, "predicted")
  names(real_distances) <- sub("-R$", "", names(real_distances))
  names(predicted_distances) <- sub("-P$", "", names(predicted_distances))

  merged_distances <- merge_distance_lists(real_distances, predicted_distances)
  saveRDS(real_distances, file.path(output_dir, "cluster_distances.real.rds"))
  saveRDS(predicted_distances, file.path(output_dir, "cluster_distances.predicted.rds"))
  saveRDS(merged_distances, file.path(output_dir, "cluster_distances.merged.rds"))

  summary_df <- rbind(
    summarize_distances(real_distances, "Real"),
    summarize_distances(predicted_distances, "Predicted")
  )
  summary_df$GeneSet <- gene_set_name
  summary_df$Backend <- backend_dir
  utils::write.csv(summary_df, file.path(output_dir, "cluster_distance_summary.csv"), row.names = FALSE)

  plot_cluster_distances(merged_distances, output_dir)

  ari_result <- compute_ari(predicted_object, ari_permutations, seed)
  saveRDS(ari_result, file.path(output_dir, "ari_result.rds"))
  ari_summary <- plot_ari(ari_result, output_dir)

  list(
    distance_summary = summary_df,
    ari_summary = ari_summary
  )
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

cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("STEP 100: Check Metacell Cluster Distances\n")
cat("=", rep("=", 70), "\n\n", sep = "")
cat("Configuration:\n")
cat(sprintf("  Sample: %s\n", as.character(config_value("SAMPLE_NAME", "unknown")[[1L]])))
cat(sprintf("  Backend: %s\n", backend_dir))
cat(sprintf("  Gene sets: %s\n", paste(gene_sets_to_process, collapse = ", ")))
cat(sprintf("  ARI permutations: %d\n", as.integer(opts$ari_permutations)))
cat("\n")

suppressPackageStartupMessages(library(Seurat))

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
    ari_permutations = opts$ari_permutations,
    seed = opts$seed
  )

  cat(sprintf("  Distance summary rows: %d\n", nrow(result$distance_summary)))
  cat(sprintf("  Observed ARI: %.3f\n", result$ari_summary$ObservedARI[[1L]]))
}

elapsed <- difftime(Sys.time(), start_time, units = "mins")
cat("\n")
cat("=", rep("=", 70), "\n", sep = "")
cat("Cluster-distance check complete\n")
cat("=", rep("=", 70), "\n", sep = "")
cat(sprintf("Elapsed time: %.2f minutes\n", as.numeric(elapsed)))
