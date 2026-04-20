#!/bin/bash
# ============================================================================
# Cluster Settings Template - ATAC-only Pipeline
# ============================================================================
# Copy to submit_settings.sh and edit for your cluster:
#   cp submit_settings.template.sh submit_settings.sh
# ============================================================================

# ─── SLURM Partition ─────────────────────────────────────────────────────────
PARTITION="compute"

# ─── Conda Environment Names ─────────────────────────────────────────────────
CONDA_ENV_R="r-bioc-43"

# ─── External Configs Directory ──────────────────────────────────────────────
# Per-dataset configs live OUTSIDE the repo. Each dataset has its own subfolder:
#   CONFIGS_DIR/SAMPLE_NAME/config.R
# Create a config for each dataset:
#   mkdir -p CONFIGS_DIR/MY_DATASET
#   cp /path/to/scMultiPreDICT/atac_only/R/config_template.R CONFIGS_DIR/MY_DATASET/config.R
CONFIGS_DIR="$HOME/scMultiPreDICT_configs/atac_only"   # <-- EDIT THIS

# ─── Log Directory ───────────────────────────────────────────────────────────
# Logs are organized as: LOG_BASE_DIR/<dataset_name>/<step_name>_<jobid>.log
LOG_BASE_DIR="$HOME/scMultiPreDICT_logs/atac_only"

# ─── Per-Step Resource Allocation ─────────────────────────────────────────────
# Step 1: Metacell Creation (LSI-based kNN smoothing)
STEP_1_CPUS=32
STEP_1_MEM="128G"
STEP_1_TIME="06:00:00"

# Step 2: Feature Extraction (peak accessibility features)
STEP_2_CPUS=32
STEP_2_MEM="128G"
STEP_2_TIME="08:00:00"

# Step 3: Linear + Random Forest Model Training
STEP_3_CPUS=32
STEP_3_MEM="200G"
STEP_3_TIME="12:00:00"

# Step 4: Neural Network Training
STEP_4_CPUS=16
STEP_4_MEM="200G"
STEP_4_TIME="24:00:00"

# ─── Optional Dense Genome-wide Bin Overrides ────────────────────────────────
# The dense genome-wide workflow has 5 steps:
#   1 = genome-wide binning
#   2 = metacell creation
#   3 = feature extraction
#   4 = linear models
#   5 = neural network
#
# If these are left unset, submit_datasets_bins_dense.sh falls back to the
# standard STEP_1 ... STEP_4 settings as follows:
#   dense step 1 -> STEP_1
#   dense step 2 -> STEP_1
#   dense step 3 -> STEP_2
#   dense step 4 -> STEP_3
#   dense step 5 -> STEP_4
#
# Uncomment and tune these if the genome-wide bin workflow needs different
# resources than the standard ATAC-only pipeline.
#
# DENSE_STEP_1_CPUS=32
# DENSE_STEP_1_MEM="192G"
# DENSE_STEP_1_TIME="12:00:00"
#
# DENSE_STEP_2_CPUS=32
# DENSE_STEP_2_MEM="128G"
# DENSE_STEP_2_TIME="06:00:00"
#
# DENSE_STEP_3_CPUS=32
# DENSE_STEP_3_MEM="128G"
# DENSE_STEP_3_TIME="08:00:00"
#
# DENSE_STEP_4_CPUS=32
# DENSE_STEP_4_MEM="200G"
# DENSE_STEP_4_TIME="12:00:00"
#
# DENSE_STEP_5_CPUS=16
# DENSE_STEP_5_MEM="200G"
# DENSE_STEP_5_TIME="24:00:00"
