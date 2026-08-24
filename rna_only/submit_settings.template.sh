#!/bin/bash
# ============================================================================
# Cluster Settings Template - RNA-only Pipeline
# ============================================================================
# Copy to submit_settings.sh and edit for your cluster:
#   cp submit_settings.template.sh submit_settings.sh
# ============================================================================

# ─── SLURM Partition ─────────────────────────────────────────────────────────
PARTITION="compute"
GPU_PARTITION="gpu"

# ─── Conda Environment Names ─────────────────────────────────────────────────
CONDA_ENV_R="r-bioc-43"
CONDA_ENV_PYTHON="python_env"

# ─── External Configs Directory ──────────────────────────────────────────────
# Per-dataset configs live OUTSIDE the repo. Each dataset has its own subfolder:
#   CONFIGS_DIR/SAMPLE_NAME/config.R
# Create a config for each dataset:
#   mkdir -p CONFIGS_DIR/MY_DATASET
#   cp /path/to/scMultiPreDICT/rna_only/R/config_template.R CONFIGS_DIR/MY_DATASET/config.R
CONFIGS_DIR="$HOME/scMultiPreDICT_configs/rna_only"   # <-- EDIT THIS

# ─── Log Directory ───────────────────────────────────────────────────────────
# Logs are organized as: LOG_BASE_DIR/<dataset_name>/<step_name>_<jobid>.log
LOG_BASE_DIR="$HOME/scMultiPreDICT_logs/rna_only"

# ─── Per-Step Resource Allocation ─────────────────────────────────────────────
# Step 1: Metacell Creation (PCA-based kNN smoothing)
STEP_1_CPUS=32
STEP_1_MEM="128G"
STEP_1_TIME="06:00:00"

# Step 2: Feature Extraction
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

# Mandatory new-model jobs submitted by ../submit_new_models.sh
XGB_CPUS=16
XGB_MEM="64G"
XGB_TIME="12:00:00"

PYTORCH_EXPORT_CPUS=4
PYTORCH_EXPORT_MEM="64G"
PYTORCH_EXPORT_TIME="06:00:00"

RESNET_CPUS=4
RESNET_MEM="64G"
RESNET_TIME="24:00:00"
RESNET_GPUS=1
RESNET_PARAM_LABEL="h128_b3_drop0.1_ep200_bs256_lr0.001_wd0.0001_pat15_seed123"
RESNET_ARGS=""

TRANSFORMER_CPUS=4
TRANSFORMER_MEM="128G"
TRANSFORMER_TIME="24:00:00"
TRANSFORMER_GPUS=1
TRANSFORMER_PARAM_LABEL="d64_h4_l2_ff128_drop0.1_ep200_bs32_lr0.001_wd0.0001_pat15_seed123"
TRANSFORMER_ARGS=""

# Fail rather than silently using CPU if a scheduled GPU is unavailable.
PYTORCH_REQUIRE_GPU=true
