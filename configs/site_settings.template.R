# ============================================================================
# SITE SETTINGS TEMPLATE
# ============================================================================
# This is the ONE file that describes YOUR cluster/user setup: where the repo
# lives, where outputs go, which conda environments to use, and the default
# QC thresholds applied to every dataset unless overridden per-row in the
# dataset manifest (configs/datasets_manifest.csv).
#
# It does NOT contain anything dataset-specific (no sample names, no raw data
# paths) — that lives in configs/datasets_manifest.csv, one row per dataset.
#
# scripts/generate_configs.R reads THIS file + the manifest and writes out:
#   - one config.R per dataset per pipeline arm (combined/rna_only/atac_only)
#   - submit_settings.sh for each pipeline arm (combined/rna_only/atac_only)
# so that a new user only has to edit two files (this one + the manifest)
# instead of hand-copying config_template.R and submit_settings.template.sh
# for every dataset and every pipeline arm.
#
# Setup (do this ONCE per cluster/user):
#   1. cp configs/site_settings.template.R configs/site_settings.R
#   2. Edit configs/site_settings.R (below) for your cluster.
#      configs/site_settings.R is gitignored — it will contain paths specific
#      to your account, so it is never committed.
#   3. Rscript scripts/generate_configs.R
#
# DO NOT edit this template directly - keep it as a reference (mirrors the
# convention already used by config_template.R and submit_settings.template.sh).
# ============================================================================

# ============================================================================
# SECTION 1: REPOSITORY & OUTPUT LOCATIONS
# ============================================================================
# EDIT THIS: Absolute path to your clone of scMultiPreDICT
REPO_DIR <- "~/scMultiPreDICT"

# EDIT THIS: Where per-dataset config.R files get written (one subfolder per
# pipeline arm is created automatically: CONFIGS_DIR_ROOT/combined/<sample>/config.R,
# CONFIGS_DIR_ROOT/rna_only/<sample>/config.R, CONFIGS_DIR_ROOT/atac_only/<sample>/config.R)
CONFIGS_DIR_ROOT <- "~/scMultiPreDICT_configs"

# EDIT THIS: Base directories for intermediate/results outputs, one pair per arm.
# These map directly to BASE_OUTPUT_DIR / BASE_RESULTS_DIR in each arm's config_template.R.
COMBINED_BASE_OUTPUT_DIR   <- "~/scMultiPreDICT_output/combined/processed"
COMBINED_BASE_RESULTS_DIR  <- "~/scMultiPreDICT_results/combined"
RNA_ONLY_BASE_OUTPUT_DIR   <- "~/scMultiPreDICT_output/rna_only/processed"
RNA_ONLY_BASE_RESULTS_DIR  <- "~/scMultiPreDICT_results/rna_only"
ATAC_ONLY_BASE_OUTPUT_DIR  <- "~/scMultiPreDICT_output/atac_only/processed"
ATAC_ONLY_BASE_RESULTS_DIR <- "~/scMultiPreDICT_results/atac_only"

# EDIT THIS: Where the legacy per-config generate_all_sbatch() helper (inside
# config_template.R) writes self-contained sbatch files, if you ever use it.
# The main multi-dataset flow (submit_all.sh / submit_datasets.sh) does NOT
# need this — it builds sbatch commands itself. Safe to leave as default.
SLURM_JOBS_DIR <- "~/scMultiPreDICT_generated_sbatch"

# ============================================================================
# SECTION 2: CONDA ENVIRONMENTS
# ============================================================================
# EDIT THIS: Conda env names, must already exist on your cluster
# (see r_requirements.txt / requirements.txt for what each one needs installed).
CONDA_ENV_R      <- "r-bioc-43"    # R + Seurat/Signac/glmnet/ranger/reticulate env
CONDA_ENV_PYTHON <- "python_env"   # scvi-tools/PyTorch env (autoencoder step only)

# Conda env reticulate uses for the Step 06 TensorFlow/Keras neural network.
# Usually the same as CONDA_ENV_R if TensorFlow is installed into that env.
CONDA_ENV_NAME <- CONDA_ENV_R

# ============================================================================
# SECTION 3: SLURM CLUSTER SETTINGS
# ============================================================================
# EDIT THIS: SLURM partition names on your cluster
SLURM_PARTITION     <- "compute"
SLURM_GPU_PARTITION <- "gpu"

# EDIT THIS: Base directory for SLURM job logs. A subfolder per pipeline arm
# is created automatically (LOG_BASE_DIR/combined, /rna_only, /atac_only),
# and submit_datasets.sh further splits by dataset within that.
LOG_BASE_DIR <- "~/scMultiPreDICT_logs"

# ============================================================================
# SECTION 4: DEFAULT QC THRESHOLDS
# ============================================================================
# Applied to every dataset in the manifest UNLESS that dataset's row supplies
# its own value in the matching qc_* column of datasets_manifest.csv.
# These are the same defaults shipped in combined/R/config_template.R.
QC_DEFAULTS <- list(
  QC_MIN_FEATURES_RNA      = 1000,  # Minimum genes detected per cell
  QC_MAX_FEATURES_RNA      = 6000,  # Maximum genes detected per cell (doublet filter)
  QC_MAX_PERCENT_MT        = 35,    # Maximum mitochondrial percentage
  QC_MIN_COUNT_ATAC        = 1000,  # Minimum ATAC fragments per cell
  QC_MAX_COUNT_ATAC        = 100000,# Maximum ATAC fragments per cell
  QC_MIN_COUNT_RNA         = 1000,  # Minimum RNA counts per cell
  QC_MAX_COUNT_RNA         = 40000, # Maximum RNA counts per cell
  QC_MAX_NUCLEOSOME_SIGNAL = 1.7,   # Maximum nucleosome signal
  QC_MIN_TSS_ENRICHMENT    = 3,     # Minimum TSS enrichment score
  QC_MIN_GENE_FRACTION     = 0.10   # Keep genes expressed in >= this fraction of cells
)
