#!/bin/bash
# ============================================================================
# Benchmark Plot Submission Helper
# ============================================================================
#
# Submits the cross-modality benchmark plotting script to SLURM.
# You can run:
#   - one job that handles all requested datasets, or
#   - separate per-dataset jobs followed by one dependent aggregate job that
#     builds the all-datasets figures.
#
# Usage:
#   ./shared/submit_benchmark_plots.sh --settings /path/to/settings.sh
#   ./shared/submit_benchmark_plots.sh --settings /path/to/settings.sh \
#       --dataset E7.5_rep1 --gene-set all
#   ./shared/submit_benchmark_plots.sh --dry-run
#
# The settings file defines cluster resources, results roots, and the output
# directory. Dataset / gene-set / split can be overridden on the command line.
# Parallel per-dataset submission can be enabled with --separate-dataset-jobs.
# ============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
DEFAULT_SETTINGS_FILE="${SCRIPT_DIR}/plot_submit_settings.sh"
SETTINGS_FILE="${SCMULTIPREDICT_PLOT_SETTINGS:-$DEFAULT_SETTINGS_FILE}"

DRY_RUN=false
DATASET_OVERRIDE=""
GENE_SET_OVERRIDE=""
SPLIT_OVERRIDE=""
OUTPUT_DIR_OVERRIDE=""
BOXPLOT_STYLE_OVERRIDE=""
SEPARATE_DATASET_JOBS_OVERRIDE=""
JOB_NAME="benchmark_plots"

while [[ $# -gt 0 ]]; do
    case $1 in
        --settings)
            SETTINGS_FILE="$2"; shift 2 ;;
        --dataset)
            DATASET_OVERRIDE="$2"; shift 2 ;;
        --gene-set|--gene_set)
            GENE_SET_OVERRIDE="$2"; shift 2 ;;
        --split)
            SPLIT_OVERRIDE="$2"; shift 2 ;;
        --boxplot-style|--boxplot_style)
            BOXPLOT_STYLE_OVERRIDE="$2"; shift 2 ;;
        --separate-dataset-jobs|--separate_dataset_jobs)
            SEPARATE_DATASET_JOBS_OVERRIDE="true"; shift ;;
        --output-dir|--output_dir)
            OUTPUT_DIR_OVERRIDE="$2"; shift 2 ;;
        --job-name)
            JOB_NAME="$2"; shift 2 ;;
        --dry-run)
            DRY_RUN=true; shift ;;
        --help|-h)
            cat << 'EOF'
Benchmark Plot Submission Helper

Usage:
  ./shared/submit_benchmark_plots.sh --settings /path/to/settings.sh [options]

Options:
  --settings PATH         Settings file with roots, output dir, and cluster config
  --dataset NAME|all      Dataset selector override
  --gene-set NAME|all     Gene-set selector override
  --split NAME            Split selector override (default usually Test)
  --boxplot-style STYLE   Modality-boxplot style: standard or template
  --separate-dataset-jobs Submit one job per dataset plus a dependent
                          aggregate job for all-datasets figures
  --output-dir PATH       Output directory override
  --job-name NAME         SLURM job name (default: benchmark_plots)
  --dry-run               Print sbatch command without submitting
  --help, -h              Show this help message

Expected settings variables:
  PARTITION, CONDA_ENV_R, PLOT_CPUS, PLOT_MEM, PLOT_TIME, LOG_BASE_DIR,
  ATAC_ROOT, RNA_ROOT, COMBINED_ROOT, OUTPUT_DIR

Optional settings variables:
  DATASET_DEFAULT, GENE_SET_DEFAULT, SPLIT_DEFAULT, BOXPLOT_STYLE_DEFAULT,
  SEPARATE_DATASET_JOBS_DEFAULT
EOF
            exit 0 ;;
        *)
            echo "Unknown option: $1 (use --help for usage)"
            exit 1 ;;
    esac
done

if [ ! -f "$SETTINGS_FILE" ]; then
    echo "ERROR: Settings file not found: $SETTINGS_FILE"
    echo ""
    echo "Start from:"
    echo "  ${SCRIPT_DIR}/plot_submit_settings.template.sh"
    exit 1
fi

source "$SETTINGS_FILE"

for var in PARTITION CONDA_ENV_R PLOT_CPUS PLOT_MEM PLOT_TIME LOG_BASE_DIR ATAC_ROOT RNA_ROOT COMBINED_ROOT OUTPUT_DIR; do
    if [ -z "${!var:-}" ]; then
        echo "ERROR: Required setting $var is missing in $SETTINGS_FILE"
        exit 1
    fi
done

DATASET_ARG="${DATASET_OVERRIDE:-${DATASET_DEFAULT:-all}}"
GENE_SET_ARG="${GENE_SET_OVERRIDE:-${GENE_SET_DEFAULT:-all}}"
SPLIT_ARG="${SPLIT_OVERRIDE:-${SPLIT_DEFAULT:-Test}}"
OUTPUT_DIR_ARG="${OUTPUT_DIR_OVERRIDE:-$OUTPUT_DIR}"
BOXPLOT_STYLE_ARG="${BOXPLOT_STYLE_OVERRIDE:-${BOXPLOT_STYLE_DEFAULT:-standard}}"
SEPARATE_DATASET_JOBS="${SEPARATE_DATASET_JOBS_OVERRIDE:-${SEPARATE_DATASET_JOBS_DEFAULT:-false}}"
SEPARATE_DATASET_JOBS="$(echo "$SEPARATE_DATASET_JOBS" | tr '[:upper:]' '[:lower:]')"

if [[ "$SEPARATE_DATASET_JOBS" != "true" && "$SEPARATE_DATASET_JOBS" != "false" ]]; then
    echo "ERROR: SEPARATE_DATASET_JOBS must be true or false"
    exit 1
fi

discover_datasets() {
    local root family ds_path
    for root in "$ATAC_ROOT" "$RNA_ROOT" "$COMBINED_ROOT"; do
        for family in LINEAR_AND_TREE_BASED NEURAL_NETWORKS; do
            if [ -d "${root}/${family}" ]; then
                for ds_path in "${root}/${family}"/*; do
                    [ -d "$ds_path" ] || continue
                    basename "$ds_path"
                done
            fi
        done
    done | sort -u
}

if [ "$DATASET_ARG" = "all" ]; then
    mapfile -t SELECTED_DATASETS < <(discover_datasets)
else
    IFS=',' read -r -a SELECTED_DATASETS <<< "$DATASET_ARG"
fi

if [ ${#SELECTED_DATASETS[@]} -eq 0 ]; then
    echo "ERROR: No datasets were resolved for submission."
    exit 1
fi

join_by_comma() {
    local IFS=','
    echo "$*"
}

submit_plot_job() {
    local job_name="$1"
    local dataset_arg="$2"
    local dependency_chain="${3:-}"
    local sbatch_args job_output job_id

    sbatch_args=(
        --job-name="$job_name"
        -p "$PARTITION"
        -N 1
        --ntasks-per-node=1
        -c "$PLOT_CPUS"
        --mem="$PLOT_MEM"
        --time="$PLOT_TIME"
        --output="${LOG_BASE_DIR}/${job_name}_%j.log"
        --error="${LOG_BASE_DIR}/${job_name}_%j.err"
        --export="ALL,ATAC_ROOT=${ATAC_ROOT},RNA_ROOT=${RNA_ROOT},COMBINED_ROOT=${COMBINED_ROOT},DATASET_ARG=${dataset_arg},GENE_SET_ARG=${GENE_SET_ARG},SPLIT_ARG=${SPLIT_ARG},OUTPUT_DIR=${OUTPUT_DIR_ARG},BOXPLOT_STYLE=${BOXPLOT_STYLE_ARG},PIPELINE_ROOT=${PIPELINE_ROOT},CONDA_ENV_NAME=${CONDA_ENV_R}"
    )

    if [ -n "$dependency_chain" ]; then
        sbatch_args+=(--dependency="afterok:${dependency_chain}")
    fi

    sbatch_args+=("${SCRIPT_DIR}/slurm/run_benchmark_plots.sbatch")

    if $DRY_RUN; then
        echo "sbatch ${sbatch_args[*]}" >&2
        echo "DRY_${job_name}"
        return 0
    fi

    job_output=$(sbatch "${sbatch_args[@]}" 2>&1)
    if [ $? -ne 0 ]; then
        echo "ERROR submitting benchmark plotting job: $job_output" >&2
        return 1
    fi

    job_id=$(echo "$job_output" | grep -oP '\d+$')
    echo "$job_id"
}

mkdir -p "$LOG_BASE_DIR"

echo ""
echo "╔══════════════════════════════════════════════════════════════╗"
echo "║           scMultiPreDICT - Benchmark Plotting               ║"
echo "╚══════════════════════════════════════════════════════════════╝"
echo ""
echo "  Pipeline root: $PIPELINE_ROOT"
echo "  Settings:      $SETTINGS_FILE"
echo "  Partition:     $PARTITION"
echo "  Conda env:     $CONDA_ENV_R"
echo "  Output dir:    $OUTPUT_DIR_ARG"
echo "  Dataset:       $DATASET_ARG"
echo "  Resolved sets: $(join_by_comma "${SELECTED_DATASETS[@]}")"
echo "  Gene set:      $GENE_SET_ARG"
echo "  Split:         $SPLIT_ARG"
echo "  Boxplot style: $BOXPLOT_STYLE_ARG"
echo "  Log dir:       $LOG_BASE_DIR"
echo "  Submission:    $( [ "$SEPARATE_DATASET_JOBS" = "true" ] && echo 'separate dataset jobs + aggregate' || echo 'single job' )"
if $DRY_RUN; then
echo "  Mode:          DRY RUN"
else
echo "  Mode:          LIVE SUBMISSION"
fi
echo ""

if [ "$SEPARATE_DATASET_JOBS" = "true" ] && [ ${#SELECTED_DATASETS[@]} -gt 1 ]; then
    dataset_job_ids=()
    echo "Submitting per-dataset plotting jobs..."

    for dataset_name in "${SELECTED_DATASETS[@]}"; do
        dataset_job_name="${JOB_NAME}_${dataset_name}"
        job_id=$(submit_plot_job "$dataset_job_name" "$dataset_name") || exit 1
        dataset_job_ids+=("$job_id")
        echo "  ${dataset_name}: ${job_id}"
    done

    dependency_chain=$(IFS=:; echo "${dataset_job_ids[*]}")
    aggregate_dataset_arg="$(join_by_comma "${SELECTED_DATASETS[@]}")"
    aggregate_job_name="${JOB_NAME}_aggregate"
    aggregate_job_id=$(submit_plot_job "$aggregate_job_name" "$aggregate_dataset_arg" "$dependency_chain") || exit 1

    echo ""
    echo "Submitted aggregate plotting job: ${aggregate_job_id}"
    echo "  Depends on: ${dependency_chain}"
    echo "  Dataset arg: ${aggregate_dataset_arg}"
    echo ""
    echo "Monitor: squeue -u $USER"
    echo "Logs:    ${LOG_BASE_DIR}/${JOB_NAME}_*.log"
    exit 0
fi

job_id=$(submit_plot_job "$JOB_NAME" "$DATASET_ARG") || exit 1
echo "Submitted benchmark plotting job: ${job_id}"
echo "Monitor: squeue -u $USER"
echo "Logs:    ${LOG_BASE_DIR}/${JOB_NAME}_${job_id}.log"
echo ""
