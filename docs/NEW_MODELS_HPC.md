# Running XGBoost, ResNet, and Transformer models

These models can be submitted in two ways:

1. as an opt-in extension of an arm's normal `submit_datasets.sh` chain; or
2. directly with `submit_new_models.sh` when feature extraction has already
   completed.

## Job graph

```text
feature output
  |-- XGBoost
  `-- PyTorch export
        |-- ResNet
        `-- Transformer
```

ResNet and Transformer are submitted with `afterok` dependencies on the
export job. A failed export therefore prevents both GPU jobs from starting.
If the PyTorch export already exists, pass `--use-existing-export` to skip the
export job and submit the GPU model directly.

## Integrated submission from the core arm pipelines

The normal arm submitters keep the new models disabled by default. Add
`--new-models` when you want the extra model branch:

```bash
combined/submit_datasets.sh \
  --datasets DATASET_NAME \
  --start-step 3 \
  --stop-step 4 \
  --settings /path/to/combined_submit_settings.sh \
  --new-models xgboost,resnet \
  --new-model-gene-set HVG \
  --dry-run
```

Use the same pattern for `rna_only/submit_datasets.sh` and
`atac_only/submit_datasets.sh`.

When feature extraction is part of the submitted step range, the new-model
branch automatically waits for that feature-extraction job. If feature
extraction is not part of the submitted range, the new-model jobs are submitted
immediately and expect the feature outputs to already exist. If the export was
already created earlier, add `--use-existing-export` so ResNet/Transformer skip
the export step too.

Valid `--new-models` values are `none`, `all`, `xgboost`, `export`, `resnet`,
and `transformer`; comma-separated combinations such as `xgboost,resnet` are
allowed. The default is `none`. You can also set
`SCMULTIPREDICT_USE_EXISTING_EXPORT=true` in the environment instead of passing
`--use-existing-export`.

## One-time environment setup

The R environment must contain `xgboost`:

```bash
conda activate r-bioc-43
Rscript -e 'stopifnot(requireNamespace("xgboost", quietly = TRUE))'
```

The Python environment must contain the native model dependencies:

```bash
conda activate python_env
python -c 'import numpy, pandas, scipy, torch; print(torch.__version__, torch.cuda.is_available())'
```

Update the real `submit_settings.sh` for the arm from the corresponding
`submit_settings.template.sh`. In particular, verify:

- `CONFIGS_DIR`
- `LOG_BASE_DIR`
- `PARTITION` and `CONDA_ENV_R`
- `GPU_PARTITION` and `CONDA_ENV_PYTHON` if running ResNet or Transformer
- XGBoost, export, ResNet, and Transformer resource values

The generator can synchronize the shared site values while retaining resource
values already present in each settings file:

```bash
Rscript scripts/generate_configs.R --sync-submit-settings
```

## Direct submission after feature extraction already exists

Use this route when you do not want to submit any core arm steps and only want
the extra model branch.

### Preview one dataset

```bash
bash submit_new_models.sh \
  --arm combined \
  --models all \
  --datasets DATASET_NAME \
  --dry-run
```

Preview XGBoost only:

```bash
bash submit_new_models.sh \
  --arm combined \
  --models xgboost \
  --datasets DATASET_NAME \
  --dry-run
```

Preview XGBoost for one gene set only, overriding `MODEL_GENE_SET` from the
dataset config:

```bash
bash submit_new_models.sh \
  --arm combined \
  --models xgboost \
  --gene-set HVG \
  --datasets DATASET_NAME \
  --dry-run
```

Use `rna_only` or `atac_only` for the other arms. Inspect the printed
partitions, environments, resources, config path, log path, and dependencies
before live submission.

### Submit

```bash
bash submit_new_models.sh \
  --arm combined \
  --models all \
  --datasets DATASET_NAME
```

Submit XGBoost only:

```bash
bash submit_new_models.sh \
  --arm combined \
  --models xgboost \
  --datasets DATASET_NAME
```

Submit XGBoost for HVGs only:

```bash
bash submit_new_models.sh \
  --arm combined \
  --models xgboost \
  --gene-set HVG \
  --datasets DATASET_NAME
```

Submit ResNet using an existing PyTorch export:

```bash
bash submit_new_models.sh \
  --arm rna_only \
  --models resnet \
  --use-existing-export \
  --gene-set HVG \
  --datasets DATASET_NAME
```

If feature extraction is still running, make every root model job wait for its
SLURM job ID:

```bash
bash submit_new_models.sh \
  --arm combined \
  --models xgboost \
  --datasets DATASET_NAME \
  --after FEATURE_JOB_ID
```

Run the command once per arm. Multiple dataset names can be comma-separated,
or `--datasets` can be omitted to submit every config under `CONFIGS_DIR`.
Valid `--models` values are `all`, `xgboost`, `export`, `resnet`, and
`transformer`. When `resnet` or `transformer` is requested, the export job is
submitted automatically and the GPU model waits for it unless
`--use-existing-export` is supplied.

`--gene-set` accepts `HVG`, `Random_genes`, or `both`. It is currently consumed
by XGBoost jobs and avoids editing dataset configs just to choose the gene set
for a model run.

## Shared result contract

All three models use the same core output contract so downstream comparisons
do not need model-specific column guessing:

- `predictions_{train,val,test}.csv`: `Cell_ID`, `Actual`, and one
  model-named prediction column (`XGBoost`, `ResNet`, or `Transformer`)
- `metrics.csv`: `Model`, `Split`, `RMSE`, `R2`, `Pearson`,
  `Spearman`, `Gene`, `GeneSet`, and `N_Features`, followed by any
  model-specific metadata
- `processing_status.csv`: `Gene`, `Status`, `Error`, and `GeneSet`,
  where `Status` is exactly `success` or `failed`

The export and XGBoost steps remove an exact target-gene match from the
predictor features before training to prevent target leakage.

## Failure behavior

- XGBoost, export, ResNet, and Transformer exit nonzero if any target gene
  fails.
- Per-gene status details are written to `processing_status.csv` for model
  jobs and to the SLURM log for export failures.
- PyTorch jobs fail if the settings require a GPU but CUDA is unavailable.
- Logs are written under
  `LOG_BASE_DIR/DATASET_NAME/new_models/`.

Do not resubmit blindly after a failure. Read the first failing gene in the
error log, correct the underlying environment/data problem, and then submit
again. Existing successful output directories are parameter-labelled so the
configured run can be identified.
