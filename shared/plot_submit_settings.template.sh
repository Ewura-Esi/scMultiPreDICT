#!/bin/bash
# ============================================================================
# Benchmark Plotting Submission Settings
# ============================================================================
# Copy this file outside the repo if you want a project-specific settings file,
# or edit a local copy in place for quick testing.
# ============================================================================

# Cluster / scheduler settings
PARTITION="compute"
CONDA_ENV_R="r-bioc-43"

# Resources for the plotting job
PLOT_CPUS="4"
PLOT_MEM="64G"
PLOT_TIME="04:00:00"

# Logging
LOG_BASE_DIR="$HOME/scMultiPreDICT_plot_logs"

# Required benchmark input roots
ATAC_ROOT="/path/to/scATAC_only/results/models"
RNA_ROOT="/path/to/scRNA_only/results/models"
COMBINED_ROOT="/path/to/scRNA_scATAC/results/models"

# Required output root
OUTPUT_DIR="/path/to/benchmark_plots"

# Optional plotting defaults
DATASET_DEFAULT="all"
GENE_SET_DEFAULT="all"
SPLIT_DEFAULT="Test"
BOXPLOT_STYLE_DEFAULT="standard"
SEPARATE_DATASET_JOBS_DEFAULT="false"
