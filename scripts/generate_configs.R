#!/usr/bin/env Rscript
# ============================================================================
# generate_configs.R
# ============================================================================
# Turns ONE site settings file (configs/site_settings.R) + ONE dataset
# manifest (configs/datasets_manifest.csv) into every per-dataset config.R
# the pipeline needs. Optionally (only with --sync-submit-settings) it can
# also sync PARTITION/conda-env/CONFIGS_DIR/LOG_BASE_DIR into each pipeline
# arm's submit_settings.sh.
#
# Why this exists: adding a dataset used to mean hand-copying an ~800-line
# config_template.R and manually editing ~10 fields, per pipeline arm, per
# dataset. That manual step is exactly where the bugs fixed in commit
# bd3a531 came from (missing/placeholder values that only surfaced hours
# into a SLURM run). This script replaces "hand-copy and edit" with
# "add one row to a spreadsheet".
#
# IMPORTANT — this script is READ-ONLY with respect to the pipeline itself:
#   - It never edits combined/R/config_template.R, rna_only/R/config_template.R,
#     atac_only/R/config_template.R, or any analysis script (01_*.R .. 09_*.R).
#   - Those template files are treated as read-only source text. This script
#     copies that text and rewrites ONLY specific, known top-level lines of
#     the form `VARNAME <- ...` (SAMPLE_NAME, INPUT_MTX, SPECIES, QC_*, the
#     conda/SLURM site settings, etc.). Every other line — helper functions,
#     derived output-path logic, model hyperparameters, comments — is copied
#     through untouched, byte for byte. If a template is ever restructured
#     such that one of these variable names no longer exists as a top-level
#     assignment, this script fails loudly (see `set_var_line()`) rather than
#     silently producing a broken config.
#
# Usage:
#   # One-time setup:
#   cp configs/site_settings.template.R      configs/site_settings.R       # edit for your cluster
#   cp configs/datasets_manifest.template.csv configs/datasets_manifest.csv # add your datasets
#
#   # Every time you add/change a dataset:
#   Rscript scripts/generate_configs.R
#
#   # Preview without writing anything:
#   Rscript scripts/generate_configs.R --dry-run
#
#   # Regenerate just one or two datasets instead of the whole manifest:
#   Rscript scripts/generate_configs.R --datasets E7.5_rep1,T_Cells
#
#   # Options:
#   Rscript scripts/generate_configs.R \
#       --site configs/site_settings.R \
#       --manifest configs/datasets_manifest.csv \
#       --arms combined,rna_only,atac_only \
#       --datasets d1,d2           # only these sample_name(s) from the manifest
#                                   # (default: every non-EXAMPLE_ row — same
#                                   # convention as submit_datasets.sh --datasets)
#       --skip-validation          # don't check that input files exist (e.g. generating
#                                   # configs from a laptop that can't see cluster storage)
#       --sync-submit-settings     # ALSO rewrite PARTITION/CONDA_ENV_*/CONFIGS_DIR/
#                                   # LOG_BASE_DIR in each arm's submit_settings.sh.
#                                   # Off by default — this edits a real repo file in
#                                   # place, so it's opt-in and always worth a --dry-run
#                                   # first. Per-step SLURM resource lines (STEP_N_*)
#                                   # are never touched, synced or not.
# ============================================================================

suppressWarnings(suppressMessages({
  # No non-base packages required on purpose: this script must run with
  # nothing more than a bare R install, before any pipeline conda env exists.
}))

# ============================================================================
# ARGUMENT PARSING
# ============================================================================
parse_args <- function(args) {
  opts <- list(
    site             = "configs/site_settings.R",
    manifest         = "configs/datasets_manifest.csv",
    arms             = c("combined", "rna_only", "atac_only"),
    datasets         = NULL,  # NULL = every non-EXAMPLE_ row in the manifest
    dry_run          = FALSE,
    skip_validation  = FALSE,
    sync_submit_settings = FALSE
  )
  i <- 1
  while (i <= length(args)) {
    a <- args[[i]]
    if (a == "--site") { opts$site <- args[[i + 1]]; i <- i + 2 }
    else if (a == "--manifest") { opts$manifest <- args[[i + 1]]; i <- i + 2 }
    else if (a == "--arms") { opts$arms <- trimws(strsplit(args[[i + 1]], ",")[[1]]); i <- i + 2 }
    else if (a == "--datasets") { opts$datasets <- trimws(strsplit(args[[i + 1]], ",")[[1]]); i <- i + 2 }
    else if (a == "--dry-run") { opts$dry_run <- TRUE; i <- i + 1 }
    else if (a == "--skip-validation") { opts$skip_validation <- TRUE; i <- i + 1 }
    else if (a == "--sync-submit-settings") { opts$sync_submit_settings <- TRUE; i <- i + 1 }
    else if (a %in% c("--help", "-h")) {
      cat("Usage: Rscript scripts/generate_configs.R [--site PATH] [--manifest PATH]\n")
      cat("           [--arms combined,rna_only,atac_only] [--datasets d1,d2] [--dry-run]\n")
      cat("           [--skip-validation] [--sync-submit-settings]\n")
      quit(save = "no", status = 0)
    } else {
      stop(sprintf("Unknown argument: %s (use --help)", a))
    }
  }
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))

# Resolve the repo root from this script's own location so the script works
# no matter what directory it's invoked from.
get_script_path <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) > 0) return(normalizePath(sub("^--file=", "", file_arg[1])))
  normalizePath("scripts/generate_configs.R", mustWork = FALSE)
}
REPO_ROOT <- dirname(dirname(get_script_path()))

resolve <- function(p) {
  if (!file.exists(p) && !grepl("^([A-Za-z]:)?[/\\\\]", p)) p <- file.path(REPO_ROOT, p)
  path.expand(p)
}

# ============================================================================
# HELPER: safely rewrite ONE top-level "VARNAME <- value" line in template text
# ============================================================================
#' Replace a top-level `VARNAME <- ...` assignment in a vector of source lines.
#' Errors loudly if the variable isn't found or is ambiguous, instead of
#' silently producing a config that looks fine but doesn't set what it claims.
set_var_line <- function(lines, varname, value, quote = TRUE, source_label = "") {
  pattern <- sprintf("^%s\\s*<-", varname)
  matches <- grep(pattern, lines)
  if (length(matches) == 0) {
    stop(sprintf(
      "generate_configs.R: expected top-level `%s <- ...` in template but did not find it.\n  Template may have changed — update the allowlist in generate_configs.R.",
      varname
    ))
  }
  if (length(matches) > 1) {
    stop(sprintf(
      "generate_configs.R: found %d top-level assignments to `%s` (expected exactly 1) — refusing to guess which one to override.",
      length(matches), varname
    ))
  }
  # format(scientific = FALSE) avoids R printing e.g. 100000 as "1e+05" —
  # functionally identical once parsed, but confusing for a human reviewing
  # a generated config.
  formatted <- if (quote) {
    if (length(value) != 1L || is.na(value)) {
      stop(sprintf("generate_configs.R: `%s` must be one non-missing string value.", varname))
    }
    # Let R perform its own string escaping. This handles both quotes and
    # Windows backslashes (for example C:\\\\Users\\\\...) correctly.
    encodeString(as.character(value), quote = '"')
  } else if (is.numeric(value)) {
    trimws(format(value, scientific = FALSE))
  } else {
    as.character(value)
  }
  suffix <- if (nzchar(source_label)) sprintf("  # [auto-generated from %s]", source_label) else ""
  lines[matches] <- sprintf("%s <- %s%s", varname, formatted, suffix)
  lines
}

#' Apply a named list of overrides (name -> list(value=, quote=)) to template lines.
apply_overrides <- function(lines, overrides, source_label) {
  for (varname in names(overrides)) {
    ov <- overrides[[varname]]
    lines <- set_var_line(lines, varname, ov$value, isTRUE(ov$quote), source_label)
  }
  lines
}

write_generated <- function(lines, out_path, dry_run) {
  if (dry_run) {
    cat(sprintf("    [DRY RUN] would write: %s\n", out_path))
    return(invisible(NULL))
  }
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, out_path)
  cat(sprintf("    wrote: %s\n", out_path))
}

# ============================================================================
# LOAD SITE SETTINGS
# ============================================================================
site_path <- resolve(opts$site)
if (!file.exists(site_path)) {
  stop(sprintf(
    "Site settings file not found: %s\n  Create it with:\n    cp configs/site_settings.template.R %s\n  then edit it for your cluster.",
    site_path, opts$site
  ))
}
site_env <- new.env()
source(site_path, local = site_env)

required_site_vars <- c(
  "REPO_DIR", "CONFIGS_DIR_ROOT", "SLURM_JOBS_DIR",
  "COMBINED_BASE_OUTPUT_DIR", "COMBINED_BASE_RESULTS_DIR",
  "RNA_ONLY_BASE_OUTPUT_DIR", "RNA_ONLY_BASE_RESULTS_DIR",
  "ATAC_ONLY_BASE_OUTPUT_DIR", "ATAC_ONLY_BASE_RESULTS_DIR",
  "CONDA_ENV_R", "CONDA_ENV_PYTHON", "CONDA_ENV_NAME",
  "SLURM_PARTITION", "SLURM_GPU_PARTITION", "LOG_BASE_DIR", "QC_DEFAULTS"
)
missing_site_vars <- setdiff(required_site_vars, ls(site_env))
if (length(missing_site_vars) > 0) {
  stop(sprintf(
    "Site settings file %s is missing required variable(s): %s",
    site_path, paste(missing_site_vars, collapse = ", ")
  ))
}
S <- as.list(site_env)  # convenience shorthand

# ============================================================================
# LOAD DATASET MANIFEST
# ============================================================================
manifest_path <- resolve(opts$manifest)
if (!file.exists(manifest_path)) {
  stop(sprintf(
    "Dataset manifest not found: %s\n  Create it with:\n    cp configs/datasets_manifest.template.csv %s\n  then add one row per dataset.",
    manifest_path, opts$manifest
  ))
}
# Read everything as character so blank QC-override cells stay "" (not
# silently coerced/typed by read.csv's column-guessing) — we parse types ourselves below.
manifest <- read.csv(manifest_path, stringsAsFactors = FALSE, colClasses = "character")

required_cols <- c("sample_name", "species", "input_mtx", "input_features", "input_barcodes", "input_fragments")
missing_cols <- setdiff(required_cols, names(manifest))
if (length(missing_cols) > 0) {
  stop(sprintf("Manifest %s is missing required column(s): %s", manifest_path, paste(missing_cols, collapse = ", ")))
}

qc_cols <- tolower(names(S$QC_DEFAULTS))  # e.g. "qc_min_features_rna"

# ---- --datasets filter: same convention as submit_datasets.sh --datasets ----
# NULL (the default) means every non-EXAMPLE_ row. If names are given, every
# one of them must exist in the manifest, or this fails loudly up front
# rather than silently generating nothing for a typo'd name.
if (!is.null(opts$datasets)) {
  available <- trimws(manifest$sample_name)
  unknown <- setdiff(opts$datasets, available)
  if (length(unknown) > 0) {
    known <- available[nzchar(available) & !grepl("^EXAMPLE_", available)]
    stop(sprintf(
      "Requested --datasets not found in manifest %s: %s\n  Available: %s",
      manifest_path, paste(unknown, collapse = ", "),
      if (length(known) > 0) paste(known, collapse = ", ") else "(none — manifest has no real rows yet)"
    ))
  }
  manifest <- manifest[available %in% opts$datasets, , drop = FALSE]
}

cat(sprintf("\n=== scMultiPreDICT config generator ===\n"))
cat(sprintf("Site settings: %s\n", site_path))
cat(sprintf("Manifest:      %s\n", manifest_path))
cat(sprintf("Arms:          %s\n", paste(opts$arms, collapse = ", ")))
cat(sprintf("Datasets:      %s\n", if (is.null(opts$datasets)) "all (every non-EXAMPLE_ row)" else paste(opts$datasets, collapse = ", ")))
cat(sprintf("Mode:          %s\n\n", if (opts$dry_run) "DRY RUN" else "WRITE"))

# ============================================================================
# GENERATE PER-DATASET config.R FILES
# ============================================================================
n_generated <- 0
n_skipped <- 0
n_errors <- 0

for (i in seq_len(nrow(manifest))) {
  row <- manifest[i, ]
  sample_name <- trimws(row$sample_name)

  if (!nzchar(sample_name)) next  # blank row

  if (grepl("^EXAMPLE_", sample_name)) {
    cat(sprintf("- %s: skipped (placeholder example row — delete or rename it in the manifest)\n", sample_name))
    n_skipped <- n_skipped + 1
    next
  }

  cat(sprintf("- %s\n", sample_name))
  species <- trimws(row$species)

  errors <- c()
  if (!species %in% c("mouse", "human")) {
    errors <- c(errors, sprintf("species must be 'mouse' or 'human', got '%s'", species))
  }

  input_paths <- c(
    input_mtx       = trimws(row$input_mtx),
    input_features  = trimws(row$input_features),
    input_barcodes  = trimws(row$input_barcodes),
    input_fragments = trimws(row$input_fragments)
  )
  if ("combined" %in% opts$arms) {
    for (field in names(input_paths)) {
      if (!nzchar(input_paths[[field]])) {
        errors <- c(errors, sprintf("%s is required for the combined arm but is blank", field))
      } else if (!opts$skip_validation && !file.exists(path.expand(input_paths[[field]]))) {
        errors <- c(errors, sprintf("%s not found: %s", field, input_paths[[field]]))
      }
    }
  }

  # Resolve QC overrides: manifest value if present & non-blank, else site default.
  qc_values <- S$QC_DEFAULTS
  for (qc_name in names(S$QC_DEFAULTS)) {
    col <- tolower(qc_name)
    if (col %in% names(row) && nzchar(trimws(row[[col]]))) {
      parsed <- suppressWarnings(as.numeric(trimws(row[[col]])))
      if (is.na(parsed)) {
        errors <- c(errors, sprintf("%s = '%s' is not numeric", col, row[[col]]))
      } else {
        qc_values[[qc_name]] <- parsed
      }
    }
  }

  if (length(errors) > 0) {
    for (e in errors) cat(sprintf("    ERROR: %s\n", e))
    n_errors <- n_errors + 1
    next
  }

  project_name <- if ("project_name" %in% names(row) && nzchar(trimws(row$project_name))) {
    trimws(row$project_name)
  } else {
    sample_name
  }

  # ---- combined arm ----
  if ("combined" %in% opts$arms) {
    template_path <- file.path(REPO_ROOT, "combined", "R", "config_template.R")
    lines <- readLines(template_path, warn = FALSE)

    overrides <- list(
      SAMPLE_NAME       = list(value = sample_name, quote = TRUE),
      PROJECT_NAME      = list(value = project_name, quote = TRUE),
      SPECIES           = list(value = species, quote = TRUE),
      INPUT_MTX         = list(value = input_paths[["input_mtx"]], quote = TRUE),
      INPUT_FEATURES    = list(value = input_paths[["input_features"]], quote = TRUE),
      INPUT_BARCODES    = list(value = input_paths[["input_barcodes"]], quote = TRUE),
      INPUT_FRAGMENTS   = list(value = input_paths[["input_fragments"]], quote = TRUE),
      REPO_DIR          = list(value = S$REPO_DIR, quote = TRUE),
      BASE_OUTPUT_DIR   = list(value = S$COMBINED_BASE_OUTPUT_DIR, quote = TRUE),
      BASE_RESULTS_DIR  = list(value = S$COMBINED_BASE_RESULTS_DIR, quote = TRUE),
      CONDA_ENV_NAME    = list(value = S$CONDA_ENV_NAME, quote = TRUE),
      CONDA_ENV_R       = list(value = S$CONDA_ENV_R, quote = TRUE),
      CONDA_ENV_PYTHON  = list(value = S$CONDA_ENV_PYTHON, quote = TRUE),
      SLURM_PARTITION   = list(value = S$SLURM_PARTITION, quote = TRUE),
      SLURM_LOG_DIR     = list(value = file.path(S$LOG_BASE_DIR, "combined"), quote = TRUE),
      SLURM_JOBS_DIR    = list(value = S$SLURM_JOBS_DIR, quote = TRUE),
      QC_MIN_FEATURES_RNA      = list(value = qc_values$QC_MIN_FEATURES_RNA, quote = FALSE),
      QC_MAX_FEATURES_RNA      = list(value = qc_values$QC_MAX_FEATURES_RNA, quote = FALSE),
      QC_MAX_PERCENT_MT        = list(value = qc_values$QC_MAX_PERCENT_MT, quote = FALSE),
      QC_MIN_COUNT_ATAC        = list(value = qc_values$QC_MIN_COUNT_ATAC, quote = FALSE),
      QC_MAX_COUNT_ATAC        = list(value = qc_values$QC_MAX_COUNT_ATAC, quote = FALSE),
      QC_MIN_COUNT_RNA         = list(value = qc_values$QC_MIN_COUNT_RNA, quote = FALSE),
      QC_MAX_COUNT_RNA         = list(value = qc_values$QC_MAX_COUNT_RNA, quote = FALSE),
      QC_MAX_NUCLEOSOME_SIGNAL = list(value = qc_values$QC_MAX_NUCLEOSOME_SIGNAL, quote = FALSE),
      QC_MIN_TSS_ENRICHMENT    = list(value = qc_values$QC_MIN_TSS_ENRICHMENT, quote = FALSE),
      QC_MIN_GENE_FRACTION     = list(value = qc_values$QC_MIN_GENE_FRACTION, quote = FALSE)
    )
    lines <- apply_overrides(lines, overrides, sprintf("%s row for '%s'", basename(manifest_path), sample_name))
    out_path <- file.path(path.expand(S$CONFIGS_DIR_ROOT), "combined", sample_name, "config.R")
    write_generated(lines, out_path, opts$dry_run)
  }

  # ---- rna_only / atac_only arms (need far less — they read combined's output) ----
  for (arm in intersect(opts$arms, c("rna_only", "atac_only"))) {
    template_path <- file.path(REPO_ROOT, arm, "R", "config_template.R")
    lines <- readLines(template_path, warn = FALSE)
    base_output <- if (arm == "rna_only") S$RNA_ONLY_BASE_OUTPUT_DIR else S$ATAC_ONLY_BASE_OUTPUT_DIR
    base_results <- if (arm == "rna_only") S$RNA_ONLY_BASE_RESULTS_DIR else S$ATAC_ONLY_BASE_RESULTS_DIR

    overrides <- list(
      SAMPLE_NAME          = list(value = sample_name, quote = TRUE),
      PROJECT_NAME         = list(value = paste0(project_name, "_", arm), quote = TRUE),
      COMBINED_PIPELINE_DIR = list(value = S$COMBINED_BASE_OUTPUT_DIR, quote = TRUE),
      SPECIES              = list(value = species, quote = TRUE),
      BASE_OUTPUT_DIR      = list(value = base_output, quote = TRUE),
      BASE_RESULTS_DIR     = list(value = base_results, quote = TRUE),
      CONDA_ENV_NAME       = list(value = S$CONDA_ENV_NAME, quote = TRUE),
      CONDA_ENV_R          = list(value = S$CONDA_ENV_R, quote = TRUE),
      CONDA_ENV_PYTHON     = list(value = S$CONDA_ENV_PYTHON, quote = TRUE),
      SLURM_PARTITION      = list(value = S$SLURM_PARTITION, quote = TRUE),
      SLURM_LOG_DIR        = list(value = file.path(S$LOG_BASE_DIR, arm), quote = TRUE)
    )
    lines <- apply_overrides(lines, overrides, sprintf("%s row for '%s'", basename(manifest_path), sample_name))
    out_path <- file.path(path.expand(S$CONFIGS_DIR_ROOT), arm, sample_name, "config.R")
    write_generated(lines, out_path, opts$dry_run)
  }

  n_generated <- n_generated + 1
}

# ============================================================================
# SYNC submit_settings.sh FOR EACH ARM (opt-in, non-destructive: known fields only)
# ============================================================================
# Only runs with --sync-submit-settings. This edits a real file that already
# lives in the repo (combined|rna_only|atac_only/submit_settings.sh) — that's
# a bigger blast radius than writing new files under CONFIGS_DIR_ROOT, so it
# requires explicit opt-in rather than happening on every run.
#
# Only PARTITION / GPU_PARTITION / conda env names / CONFIGS_DIR / LOG_BASE_DIR
# come from site_settings.R. Per-step SLURM resource sizing (STEP_1_CPUS, etc.)
# is left completely untouched if the file already exists, so hand-tuned
# resource allocations are never overwritten by this script. Known site fields
# that are absent from an older settings file are appended so newly required
# runtime settings are not silently omitted.
if (!opts$sync_submit_settings) {
  cat("\n(Skipping submit_settings.sh sync — pass --sync-submit-settings to update PARTITION/CONDA_ENV/CONFIGS_DIR/LOG_BASE_DIR in each arm's submit_settings.sh.)\n")
} else {
cat("\n=== Syncing submit_settings.sh for each requested arm ===\n")
for (arm in opts$arms) {
  arm_dir <- file.path(REPO_ROOT, arm)
  settings_path <- file.path(arm_dir, "submit_settings.sh")
  template_path <- file.path(arm_dir, "submit_settings.template.sh")
  if (!file.exists(template_path)) next

  base_lines <- if (file.exists(settings_path)) readLines(settings_path, warn = FALSE) else readLines(template_path, warn = FALSE)

  bash_set <- function(lines, varname, value) {
    pattern <- sprintf("^%s=", varname)
    matches <- grep(pattern, lines)
    quoted <- sprintf('"%s"', gsub('"', '\\"', value, fixed = TRUE))
    if (length(matches) == 0) return(c(lines, sprintf("%s=%s", varname, quoted)))
    lines[matches[1]] <- sprintf("%s=%s", varname, quoted)
    lines
  }

  base_lines <- bash_set(base_lines, "PARTITION", S$SLURM_PARTITION)
  base_lines <- bash_set(base_lines, "GPU_PARTITION", S$SLURM_GPU_PARTITION)
  base_lines <- bash_set(base_lines, "CONDA_ENV_R", S$CONDA_ENV_R)
  base_lines <- bash_set(base_lines, "CONDA_ENV_PYTHON", S$CONDA_ENV_PYTHON)
  base_lines <- bash_set(base_lines, "CONFIGS_DIR", file.path(path.expand(S$CONFIGS_DIR_ROOT), arm))
  base_lines <- bash_set(base_lines, "LOG_BASE_DIR", file.path(path.expand(S$LOG_BASE_DIR), arm))

  write_generated(base_lines, settings_path, opts$dry_run)
}
}

# ============================================================================
# SUMMARY
# ============================================================================
cat(sprintf("\n=== Done: %d dataset(s) generated, %d skipped (examples), %d with errors ===\n",
            n_generated, n_skipped, n_errors))
if (n_errors > 0) {
  cat("Fix the errors above and re-run before submitting jobs.\n")
  quit(save = "no", status = 1)
}
if (!opts$dry_run && n_generated > 0) {
  cat(sprintf("\nNext: preview the SLURM submission plan with:\n  cd combined && ./submit_datasets.sh --dry-run\n"))
}
