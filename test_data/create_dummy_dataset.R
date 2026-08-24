#!/usr/bin/env Rscript
# ============================================================================
# Create Dummy Multiome Dataset for Pipeline Testing
# ============================================================================
# This script generates a small synthetic 10X multiome dataset to test
# the scMultiPreDICT pipeline without requiring real data.
#
# Usage: Rscript create_dummy_dataset.R
#
# Output files:
#   - matrix.mtx.gz (sparse RNA count matrix)
#   - features.tsv.gz (gene names)
#   - barcodes.tsv.gz (cell barcodes)
#   - fragments.tsv.gz (ATAC fragments - sorted, indexed)
#   - target_genes_hvg_100.txt (dummy HVG list)
#   - target_genes_random_100.txt (dummy random gene list)
# ============================================================================

suppressPackageStartupMessages({
  library(Matrix)
})

set.seed(2025)

# ============================================================================
# Configuration
# ============================================================================
N_CELLS <- 500       # Number of cells (small for fast testing)
N_GENES <- 2000      # Number of genes
N_PEAKS <- 5000      # Number of ATAC peaks
N_FRAGMENTS <- 50000 # Number of ATAC fragments
SPECIES <- "mouse"   # "mouse" or "human"

OUTPUT_DIR <- dirname(normalizePath(commandArgs(trailingOnly = FALSE)[grep("--file=", commandArgs(trailingOnly = FALSE))] |> sub("--file=", "", x = _), mustWork = FALSE))
if (is.na(OUTPUT_DIR) || OUTPUT_DIR == "") {
  OUTPUT_DIR <- "."
}
OUTPUT_DIR <- file.path(OUTPUT_DIR, "dummy_multiome")

cat("============================================================\n")
cat("Creating Dummy Multiome Dataset for Pipeline Testing\n")
cat("============================================================\n\n")

cat(sprintf("Output directory: %s\n", OUTPUT_DIR))
cat(sprintf("Cells: %d | Genes: %d | Peaks: %d\n\n", N_CELLS, N_GENES, N_PEAKS))

# Create output directory
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTPUT_DIR, "target_genes"), recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# Generate Cell Barcodes
# ============================================================================
cat("Generating cell barcodes...\n")

# Standard 10X barcode format: 16 nucleotides + "-1"
nucleotides <- c("A", "C", "G", "T")
generate_barcode <- function(n) {
  paste0(paste0(sample(nucleotides, 16, replace = TRUE), collapse = ""), "-1")
}
barcodes <- sapply(1:N_CELLS, function(x) generate_barcode())

# Save barcodes
barcodes_file <- file.path(OUTPUT_DIR, "barcodes.tsv.gz")
writeLines(barcodes, gzfile(barcodes_file))
cat(sprintf("  Saved: %s\n", basename(barcodes_file)))

# ============================================================================
# Generate Gene Names (Features)
# ============================================================================
cat("Generating gene names...\n")

if (SPECIES == "mouse") {
  # Mouse gene naming convention: Capitalized first letter
  gene_prefixes <- c("Sox", "Pou", "Klf", "Nanog", "Oct", "Gata", "Tbx", "Foxa",
                     "Cdx", "Hox", "Pax", "Myc", "Fos", "Jun", "Egr", "Atf",
                     "Nfe", "Irf", "Stat", "Smad", "Runx", "Ets", "Tcf", "Lef")
} else {
  # Human gene naming: ALL CAPS
  gene_prefixes <- c("SOX", "POU", "KLF", "NANOG", "OCT", "GATA", "TBX", "FOXA",
                     "CDX", "HOX", "PAX", "MYC", "FOS", "JUN", "EGR", "ATF",
                     "NFE", "IRF", "STAT", "SMAD", "RUNX", "ETS", "TCF", "LEF")
}

genes <- character(N_GENES)
for (i in 1:N_GENES) {
  prefix <- sample(gene_prefixes, 1)
  suffix <- sample(1:999, 1)
  genes[i] <- paste0(prefix, suffix)
}
# Make unique
genes <- make.unique(genes)

# Create features file (3 columns: gene_id, gene_name, feature_type)
# First RNA genes
features_rna <- data.frame(
  gene_id = paste0("ENSMUSG", sprintf("%011d", 1:N_GENES)),
  gene_name = genes,
  feature_type = rep("Gene Expression", N_GENES)
)

# Define chromosomes and sizes for peak generation
if (SPECIES == "mouse") {
  chromosomes <- c(paste0("chr", 1:19), "chrX", "chrY")
  chrom_sizes <- c(195471971, 182113224, 160039680, 156508116, 151834684,
                   149736546, 145441459, 129401213, 124595110, 130694993,
                   122082543, 120129022, 120421639, 124902244, 104043685,
                   98207768, 94987271, 90702639, 61431566, 171031299, 91744698)
} else {
  chromosomes <- c(paste0("chr", 1:22), "chrX", "chrY")
  chrom_sizes <- c(248956422, 242193529, 198295559, 190214555, 181538259,
                   170805979, 159345973, 145138636, 138394717, 133797422,
                   135086622, 133275309, 114364328, 107043718, 101991189,
                   90338345, 83257441, 80373285, 58617616, 64444167,
                   46709983, 50818468, 156040895, 57227415)
}

# Generate ATAC peak names
cat("Generating ATAC peak names...\n")
peak_names <- character(N_PEAKS)
for (i in 1:N_PEAKS) {
  chr_idx <- sample(1:length(chromosomes), 1)
  chr <- chromosomes[chr_idx]
  chr_size <- chrom_sizes[chr_idx]
  
  # Random start position
  start <- sample(1:(chr_size - 2000), 1)
  # Peak width: 200-1000bp (typical ATAC-seq peaks)
  peak_width <- sample(200:1000, 1)
  end <- start + peak_width
  
  peak_names[i] <- paste0(chr, ":", start, "-", end)
}

# Add ATAC peaks to features
features_atac <- data.frame(
  gene_id = peak_names,
  gene_name = peak_names,
  feature_type = rep("Peaks", N_PEAKS)
)

# Combine RNA and ATAC features
features_df <- rbind(features_rna, features_atac)

features_file <- file.path(OUTPUT_DIR, "features.tsv.gz")
write.table(features_df, gzfile(features_file), sep = "\t", col.names = FALSE, 
            row.names = FALSE, quote = FALSE)
cat(sprintf("  Saved: %s\n", basename(features_file)))

# ============================================================================
# Generate Count Matrix (RNA + ATAC combined)
# ============================================================================
cat("Generating sparse count matrix (RNA + ATAC)...\n")

# RNA counts: ~8% non-zero
n_nonzero_rna <- round(N_GENES * N_CELLS * 0.08)
row_idx_rna <- sample(1:N_GENES, n_nonzero_rna, replace = TRUE)
col_idx_rna <- sample(1:N_CELLS, n_nonzero_rna, replace = TRUE)
values_rna <- rnbinom(n_nonzero_rna, size = 0.5, mu = 5) + 1

# ATAC counts: ~5% non-zero (sparser than RNA)
n_nonzero_atac <- round(N_PEAKS * N_CELLS * 0.05)
row_idx_atac <- sample(1:N_PEAKS, n_nonzero_atac, replace = TRUE) + N_GENES  # offset by N_GENES
col_idx_atac <- sample(1:N_CELLS, n_nonzero_atac, replace = TRUE)
values_atac <- rnbinom(n_nonzero_atac, size = 0.3, mu = 2) + 1  # ATAC typically lower counts

# Combine RNA and ATAC
all_rows <- c(row_idx_rna, row_idx_atac)
all_cols <- c(col_idx_rna, col_idx_atac)
all_values <- c(values_rna, values_atac)

# Feature names (RNA genes + ATAC peaks)
all_features <- c(genes, peak_names)

# Create sparse matrix
count_matrix <- sparseMatrix(
  i = all_rows,
  j = all_cols,
  x = all_values,
  dims = c(N_GENES + N_PEAKS, N_CELLS),
  dimnames = list(all_features, barcodes)
)

# Save in Matrix Market format
matrix_file <- file.path(OUTPUT_DIR, "matrix.mtx.gz")
writeMM(count_matrix, sub("\\.gz$", "", matrix_file))
system(paste("gzip -f", sub("\\.gz$", "", matrix_file)))
cat(sprintf("  Saved: %s\n", basename(matrix_file)))
cat(sprintf("    RNA: %d genes (%.1f%% non-zero)\n", N_GENES, 
            100 * n_nonzero_rna / (N_GENES * N_CELLS)))
cat(sprintf("    ATAC: %d peaks (%.1f%% non-zero)\n", N_PEAKS,
            100 * n_nonzero_atac / (N_PEAKS * N_CELLS)))

# ============================================================================
# Generate ATAC Fragments File
# ============================================================================
cat("Generating ATAC fragments file...\n")

# chromosomes and chrom_sizes already defined above for peak generation

# Generate random fragments
fragments <- data.frame(
  chrom = character(N_FRAGMENTS),
  start = integer(N_FRAGMENTS),
  end = integer(N_FRAGMENTS),
  barcode = character(N_FRAGMENTS),
  count = integer(N_FRAGMENTS),
  stringsAsFactors = FALSE
)

for (i in 1:N_FRAGMENTS) {
  chr_idx <- sample(1:length(chromosomes), 1)
  chr <- chromosomes[chr_idx]
  chr_size <- chrom_sizes[chr_idx]
  
  # Random start position
  start <- sample(1:(chr_size - 1000), 1)
  # Fragment length: 100-800bp (typical for ATAC-seq)
  frag_length <- sample(100:800, 1)
  end <- start + frag_length
  
  fragments$chrom[i] <- chr
  fragments$start[i] <- start
  fragments$end[i] <- end
  fragments$barcode[i] <- sample(barcodes, 1)
  fragments$count[i] <- 1
}

# Sort by chromosome and position
fragments <- fragments[order(fragments$chrom, fragments$start), ]

# Save fragments file (write as plain text first)
fragments_file_txt <- file.path(OUTPUT_DIR, "fragments.tsv")
write.table(fragments, fragments_file_txt, sep = "\t", col.names = FALSE,
            row.names = FALSE, quote = FALSE)
cat(sprintf("  Saved: %s (%d fragments)\n", basename(fragments_file_txt), N_FRAGMENTS))

# Compress with bgzip and create tabix index
# Check if bgzip and tabix are available
bgzip_available <- system("which bgzip", ignore.stdout = TRUE, ignore.stderr = TRUE) == 0
tabix_available <- system("which tabix", ignore.stdout = TRUE, ignore.stderr = TRUE) == 0

fragments_file <- file.path(OUTPUT_DIR, "fragments.tsv.gz")

if (bgzip_available && tabix_available) {
  cat("  Compressing with bgzip and creating tabix index...\n")
  # Compress with bgzip
  system(paste("bgzip -f", fragments_file_txt), ignore.stdout = TRUE)
  # Create tabix index
  system(paste("tabix -p bed", fragments_file), ignore.stdout = TRUE)
  if (file.exists(paste0(fragments_file, ".tbi"))) {
    cat("  Created: fragments.tsv.gz and fragments.tsv.gz.tbi\n")
  }
} else {
  cat("  NOTE: bgzip/tabix not found - compressing with gzip instead\n")
  system(paste("gzip -f", fragments_file_txt), ignore.stdout = TRUE)
  cat("  The pipeline may have issues with non-bgzip compressed fragments.\n")
  cat("  To create proper bgzip file manually:\n")
  cat("    module load htslib\n")
  cat("    gunzip fragments.tsv.gz\n")
  cat("    bgzip fragments.tsv\n")
  cat("    tabix -p bed fragments.tsv.gz\n")
}

# ============================================================================
# Generate Target Gene Lists
# ============================================================================
cat("Generating target gene lists...\n")

# Extract just RNA portion for gene statistics
rna_matrix <- count_matrix[1:N_GENES, , drop = FALSE]

# Calculate gene statistics for "HVG" selection
gene_means <- Matrix::rowMeans(rna_matrix)
gene_vars <- apply(rna_matrix, 1, var)
gene_cv <- gene_vars / (gene_means + 0.01)

# Select top 100 "HVGs" by coefficient of variation
hvg_idx <- order(gene_cv, decreasing = TRUE)[1:100]
hvg_genes <- genes[hvg_idx]

# Select 100 random non-HVG genes
non_hvg_idx <- setdiff(1:N_GENES, hvg_idx)
random_idx <- sample(non_hvg_idx, 100)
random_genes <- genes[random_idx]

# Save target gene lists
hvg_file <- file.path(OUTPUT_DIR, "target_genes", "target_genes_hvg_100.txt")
writeLines(hvg_genes, hvg_file)
cat(sprintf("  Saved: target_genes/target_genes_hvg_100.txt\n"))

random_file <- file.path(OUTPUT_DIR, "target_genes", "target_genes_random_100.txt")
writeLines(random_genes, random_file)
cat(sprintf("  Saved: target_genes/target_genes_random_100.txt\n"))

# ============================================================================
# Summary
# ============================================================================
cat("\n============================================================\n")
cat("Dummy Dataset Created Successfully!\n")
cat("============================================================\n\n")

cat("Files created in:", OUTPUT_DIR, "\n\n")

cat("Input files for combined pipeline:\n")
cat(sprintf("  INPUT_MTX        = \"%s\"\n", normalizePath(matrix_file)))
cat(sprintf("  INPUT_FEATURES   = \"%s\"\n", normalizePath(features_file)))
cat(sprintf("  INPUT_BARCODES   = \"%s\"\n", normalizePath(barcodes_file)))
cat(sprintf("  INPUT_FRAGMENTS  = \"%s\"\n", normalizePath(fragments_file)))
cat("\n")
cat("Target gene files:\n")
cat(sprintf("  HVG_GENE_FILE    = \"%s\"\n", normalizePath(hvg_file)))
cat(sprintf("  RANDOM_GENE_FILE = \"%s\"\n", normalizePath(random_file)))
cat("\n")

cat("Dataset statistics:\n")
cat(sprintf("  Cells: %d\n", N_CELLS))
cat(sprintf("  Genes: %d\n", N_GENES))
cat(sprintf("  ATAC fragments: %d\n", N_FRAGMENTS))
cat(sprintf("  RNA matrix sparsity: %.1f%%\n", 100 * (1 - length(rna_matrix@x) / (N_GENES * N_CELLS))))
cat(sprintf("  Species: %s\n", SPECIES))
cat("\n")

cat("Next steps:\n")
cat("  1. Copy combined/R/config_template.R to combined/config.R\n")
cat("  2. Update config.R with the paths shown above\n")
cat("  3. Run: cd combined && Rscript run_pipeline.R --config config.R --steps 1\n")
