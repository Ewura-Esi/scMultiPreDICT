# Adding Datasets (config generator)

This document is for anyone — including someone new to this repo — who wants to
run the pipeline on their own dataset(s) without hand-editing `config_template.R`
or `submit_settings.template.sh`.

It complements [MULTI_DATASET_GUIDE.md](MULTI_DATASET_GUIDE.md), which explains how
SLURM submission itself works once configs exist. This document is only about
*producing* those configs.

## Why this exists

Each dataset historically needed a hand-copied, hand-edited `config.R` per pipeline
arm (`combined`, `rna_only`, `atac_only`) — roughly 10 fields to get right out of an
~800-line template, repeated for every dataset. Manual copy/edit is exactly where
bugs like the ones fixed in commit `bd3a531` came from (missing exports, placeholder
values that only surfaced hours into a SLURM run).

`scripts/generate_configs.R` replaces that with: **one spreadsheet row per dataset,
one command to regenerate everything.**

It is read-only with respect to the pipeline itself — it never edits
`combined/R/config_template.R`, `rna_only/R/config_template.R`,
`atac_only/R/config_template.R`, or any analysis script (`01_*.R` … `09_*.R`). It
reads those templates and rewrites only specific, known lines
(`SAMPLE_NAME <- ...`, `INPUT_MTX <- ...`, `QC_MAX_PERCENT_MT <- ...`, etc.);
everything else — helper functions, derived output-path logic, model
hyperparameters — is copied through unchanged.

## One-time setup (per cluster / per user)

Two files describe everything that's specific to *you* rather than to any one
dataset. Both are gitignored — real values (your paths, your conda env names)
are never committed, only the `.template` versions are tracked.

```bash
cp configs/site_settings.template.R       configs/site_settings.R
cp configs/datasets_manifest.template.csv configs/datasets_manifest.csv
```

### `configs/site_settings.R`

Edit this once. It has four sections:
1. **Repo & output locations** — `REPO_DIR`, `CONFIGS_DIR_ROOT`, and the
   `*_BASE_OUTPUT_DIR` / `*_BASE_RESULTS_DIR` pair for each pipeline arm.
2. **Conda environments** — `CONDA_ENV_R`, `CONDA_ENV_PYTHON`, `CONDA_ENV_NAME`.
3. **SLURM cluster settings** — `SLURM_PARTITION`, `LOG_BASE_DIR`.
4. **Default QC thresholds** (`QC_DEFAULTS`) — applied to every dataset unless a
   manifest row overrides a specific value (see below). These match the defaults
   already shipped in `combined/R/config_template.R`.

### `configs/datasets_manifest.csv`

One row per dataset. Required columns: `sample_name`, `species`
(`mouse`/`human`), `input_mtx`, `input_features`, `input_barcodes`,
`input_fragments`.

Every dataset is different biologically, so **QC thresholds are per-dataset, not
global** — the manifest has one optional override column per QC parameter
(`qc_min_features_rna`, `qc_max_percent_mt`, `qc_min_tss_enrichment`, etc., matching
`QC_DEFAULTS` in site settings). Leave a cell blank to use the site default for that
field; fill it in to override it for that dataset only:

```csv
sample_name,species,input_mtx,input_features,input_barcodes,input_fragments,qc_max_percent_mt,qc_min_tss_enrichment
E7.5_rep1,mouse,/data/e75_rep1/matrix.mtx.gz,/data/e75_rep1/features.tsv.gz,/data/e75_rep1/barcodes.tsv.gz,/data/e75_rep1/fragments.tsv.gz,,
PBMC_10k,human,/data/pbmc10k/matrix.mtx.gz,/data/pbmc10k/features.tsv.gz,/data/pbmc10k/barcodes.tsv.gz,/data/pbmc10k/fragments.tsv.gz,20,5
```
Here `E7.5_rep1` uses the site-wide QC defaults for everything; `PBMC_10k`
overrides `qc_max_percent_mt` and `qc_min_tss_enrichment` because it needs
stricter filtering, and leaves every other QC field at the default.

The shipped template includes two `EXAMPLE_`-prefixed placeholder rows — the
generator always skips rows whose `sample_name` starts with `EXAMPLE_`, so you
can delete them or just add your real rows above/below them.

## Every time you add or change a dataset

```bash
# Preview what would be written, without touching disk:
Rscript scripts/generate_configs.R --dry-run

# Write the configs:
Rscript scripts/generate_configs.R
```

This validates every row first (input files exist, species is `mouse`/`human`,
QC overrides parse as numbers) and reports all errors before writing anything —
a row with an error is skipped, but doesn't block other valid rows in the same
run. Then, for each valid dataset, it writes:

```
CONFIGS_DIR_ROOT/combined/<sample_name>/config.R
CONFIGS_DIR_ROOT/rna_only/<sample_name>/config.R
CONFIGS_DIR_ROOT/atac_only/<sample_name>/config.R
```

Point each arm's `submit_settings.sh` (`CONFIGS_DIR`) at the matching
`CONFIGS_DIR_ROOT/<arm>` subfolder, and `submit_datasets.sh` / `submit_all.sh`
will auto-discover the new dataset — no other changes needed.

Useful flags:
- `--datasets d1,d2` — only regenerate these `sample_name`(s) instead of every
  row in the manifest (same convention as `submit_datasets.sh --datasets`).
  A name that isn't in the manifest fails loudly and lists what's available,
  rather than silently generating nothing.
- `--arms combined` — only generate the combined arm (skip rna_only/atac_only)
- `--skip-validation` — don't check that input files exist (e.g. generating
  configs from a machine that can't see cluster storage)
- `--site PATH` / `--manifest PATH` — use files outside the default `configs/` location

These combine, e.g. regenerate just the combined-arm config for one dataset:
```bash
Rscript scripts/generate_configs.R --datasets E7.5_rep1 --arms combined
```

## Keeping `submit_settings.sh` in sync (optional)

`configs/site_settings.R` also holds the values that used to require editing
`submit_settings.sh` by hand in each of `combined/`, `rna_only/`, `atac_only/`
(`PARTITION`, `CONDA_ENV_R`, `CONDA_ENV_PYTHON`, `CONFIGS_DIR`, `LOG_BASE_DIR`).
Passing `--sync-submit-settings` updates just those fields in each arm's
`submit_settings.sh`, leaving everything else — including any hand-tuned
`STEP_N_CPUS` / `STEP_N_MEM` / `STEP_N_TIME` resource values — untouched:

```bash
Rscript scripts/generate_configs.R --sync-submit-settings --dry-run   # preview first
Rscript scripts/generate_configs.R --sync-submit-settings
```

This is **off by default** because it edits a file that already lives in the repo
(`combined/submit_settings.sh` etc.) rather than writing new files — always
`--dry-run` it first, especially if you're not sure whether a value was hand-tuned.

## Onboarding a new user from scratch

1. Install dependencies (`combined/install_packages.R --species=mouse|human`, see
   `r_requirements.txt` / `requirements.txt`).
2. `cp configs/site_settings.template.R configs/site_settings.R` and edit it for
   your cluster (partition name, conda env names, where you want outputs to go).
3. `cp configs/datasets_manifest.template.csv configs/datasets_manifest.csv` and
   add a row for each dataset.
4. `Rscript scripts/generate_configs.R --dry-run`, review the plan, then re-run
   without `--dry-run`.
5. `cd combined && ./submit_datasets.sh --dry-run` to preview the SLURM submission
   plan before it touches the cluster.
6. If you want to sanity-check the whole chain first without real data, run steps
   2-5 against `test_data/dummy_multiome/` (see `test_data/test_config.R`) before
   pointing at real datasets.

No step in that list requires opening `config_template.R`, a `.sbatch` file, or
any file under `combined/R/`, `rna_only/R/`, or `atac_only/R/`.
