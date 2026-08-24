#!/usr/bin/env bash
# ============================================================================
# Submit Cross-Dataset Peak-Consensus Transfer
# ============================================================================
# Preferred user-facing name for the full consensus-peak workflow.
#
# What it does:
#   1. submits a Slurm prep job
#   2. prep job builds consensus peaks
#   3. prep job runs consensus feature extraction and within-dataset training
#   4. prep job submits final cross-dataset pretrained transfer jobs
#
# The original implementation lives in run_peak_consensus_cross_dataset.sh.
# This file exists to give the workflow a clearer name.
# ============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

exec bash "$SCRIPT_DIR/run_peak_consensus_cross_dataset.sh" "$@"
