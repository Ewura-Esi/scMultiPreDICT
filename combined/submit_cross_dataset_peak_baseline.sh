#!/bin/bash
# ============================================================================
# Submit Cross-Dataset Baseline Peak Transfer
# ============================================================================
# User-facing convenience wrapper for the baseline peak-based transfer path.
#
# What it does:
#   - uses the existing per-dataset peak feature space (peak_approach)
#   - reuses saved source models (pretrained mode)
#   - submits the final cross-dataset jobs through submit_cross_datasets.sh
# ============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEFAULT_SETTINGS_FILE="${SCRIPT_DIR}/submit_settings.sh"
SETTINGS_FILE="${SCMULTIPREDICT_SETTINGS:-$DEFAULT_SETTINGS_FILE}"

PAIRS=""
GENE_SET="HVG"
MODELS="linear"
RUN_LABEL="peak_baseline"
EXTERNAL_SPLITS="test"
DRY_RUN=false

usage() {
  cat <<'EOF'
Submit Cross-Dataset Baseline Peak Transfer

Usage:
  bash combined/submit_cross_dataset_peak_baseline.sh --pairs A:B [options]

What this wrapper does:
  - feature arm: peak_approach
  - model mode: pretrained
  - submits cross-dataset jobs only

Options:
  --pairs A:B            Dataset pair to evaluate (required)
  --settings PATH        Path to combined submit_settings.sh
  --gene-set SET         HVG, Random_genes, or both (default: HVG)
  --models LIST          linear, nn, or linear,nn (default: linear)
  --external-splits LIST test, all, or train,validation,test (default: test)
  --run-label LABEL      Output/log folder label (default: peak_baseline)
  --dry-run              Preview the underlying submit command only
  --help, -h             Show this help
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --pairs)
      PAIRS="$2"; shift 2 ;;
    --settings)
      SETTINGS_FILE="$2"; shift 2 ;;
    --gene-set)
      GENE_SET="$2"; shift 2 ;;
    --models)
      MODELS="$2"; shift 2 ;;
    --external-splits)
      EXTERNAL_SPLITS="$2"; shift 2 ;;
    --run-label)
      RUN_LABEL="$2"; shift 2 ;;
    --dry-run)
      DRY_RUN=true; shift ;;
    --help|-h)
      usage; exit 0 ;;
    *)
      echo "Unknown option: $1" >&2
      usage
      exit 1 ;;
  esac
done

if [[ -z "$PAIRS" ]]; then
  echo "ERROR: --pairs is required." >&2
  usage
  exit 1
fi

cmd=(
  bash "$SCRIPT_DIR/submit_cross_datasets.sh"
  --settings "$SETTINGS_FILE"
  --pairs "$PAIRS"
  --feature-arm peak_approach
  --model-mode pretrained
  --gene-set "$GENE_SET"
  --models "$MODELS"
  --external-splits "$EXTERNAL_SPLITS"
  --run-label "$RUN_LABEL"
)

if $DRY_RUN; then
  cmd+=(--dry-run)
fi

echo "Submitting baseline peak cross-dataset transfer"
printf '  %q' "${cmd[@]}"
echo
"${cmd[@]}"
