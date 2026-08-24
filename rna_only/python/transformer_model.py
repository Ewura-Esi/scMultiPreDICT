#!/usr/bin/env python3
# ============================================================================
# Step_130: Gene Expression Prediction - Transformer (native PyTorch, RNA-only)
# ============================================================================
# Standalone addition to the pipeline (new script, nothing else edited).
# Trains a small feature-token transformer per gene, reading the CSVs
# rna_only/R/11_export_features_for_pytorch.R already produced.
#
# This arm's features are ALL HVG expression values — rna_only has no ATAC
# peaks at all, so there is no genomic position for any feature to encode.
# Unlike combined/python/transformer_model.py (which mixes peak + HVG tokens
# and needs positional encoding for the peak half) or atac_only's variant
# (all peaks, all positionally encoded), this variant has NO positional-
# encoding machinery at all. Each token combines its expression value with a
# learned identity embedding for the predictor gene, so attention can
# distinguish which HVG produced each value without inventing a genomic order.
#
# Input:  <input-dir>/<gene_name>/{train,val,test}.csv
#         (written by rna_only/R/11_export_features_for_pytorch.R;
#          feature_metadata.csv is written too but not needed here — every
#          row in it is just Feature_Type="hvg" with no coordinates)
# Output: <output-dir>/<gene_name>/metrics.csv, predictions_{train,val,test}.csv,
#         transformer_model.pt, transformer_model_metadata.json — same schema
#         shape as 10_xgboost_model.R's / resnet_model.py's output, so all
#         three are directly comparable.
#
# Usage:
#   python rna_only/python/transformer_model.py \
#       --input-dir  /path/to/features_extracted_pytorch/.../Random_genes \
#       --output-dir /path/to/results/models/TRANSFORMER/.../Random_genes \
#       --sample-name E7.5_rep1 --gene-set Random_genes
# ============================================================================

import argparse
import json
import os
import resource
import sys
import time

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from scipy import stats


# ============================================================================
# CLI
# ============================================================================
def get_args():
    parser = argparse.ArgumentParser(description="Train a feature-token transformer per gene (RNA-only)")
    parser.add_argument("--input-dir", type=str, required=True,
                        help="Directory of per-gene exports from 11_export_features_for_pytorch.R")
    parser.add_argument("--output-dir", type=str, required=True,
                        help="Directory to write per-gene results")
    parser.add_argument("--sample-name", type=str, default="sample")
    parser.add_argument("--gene-set", type=str, default=None,
                        help="Label recorded in metrics.csv (default: basename of --input-dir)")
    parser.add_argument("--genes", type=str, default=None,
                        help="Comma-separated gene names to process (default: every subfolder found)")
    parser.add_argument("--max-genes", type=int, default=None,
                        help="Optional first N genes to run; useful for small SLURM smoke tests")
    parser.add_argument("--d-model", type=int, default=64, help="Token embedding dimension")
    parser.add_argument("--n-heads", type=int, default=4)
    parser.add_argument("--n-layers", type=int, default=2)
    parser.add_argument("--dim-feedforward", type=int, default=128)
    parser.add_argument("--dropout", type=float, default=0.1)
    parser.add_argument("--pooling", choices=["mean", "attention"], default="mean",
                        help="Token pooling after the Transformer encoder. 'attention' saves per-feature attention summaries.")
    parser.add_argument("--epochs", type=int, default=200, help="Max epochs (early stopping usually stops sooner)")
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--weight-decay", type=float, default=1e-4,
                        help="AdamW weight decay, applied only to weight/embedding matrices (not biases/LayerNorm)")
    parser.add_argument("--lr-scheduler", choices=["none", "plateau"], default="none",
                        help="Optional learning-rate scheduler. 'plateau' reduces LR when validation loss stalls.")
    parser.add_argument("--lr-factor", type=float, default=0.5,
                        help="LR reduction factor when --lr-scheduler plateau is used")
    parser.add_argument("--lr-patience", type=int, default=5,
                        help="Scheduler patience when --lr-scheduler plateau is used")
    parser.add_argument("--min-lr", type=float, default=1e-6,
                        help="Minimum learning rate when --lr-scheduler plateau is used")
    parser.add_argument("--patience", type=int, default=15, help="Early stopping patience (epochs w/o val improvement)")
    parser.add_argument("--seed", type=int, default=123)
    parser.add_argument("--use-cpu", action="store_true", help="Force CPU training")
    parser.add_argument("--save-model", action="store_true", default=True)
    parser.add_argument("--no-save-model", dest="save_model", action="store_false")
    parser.add_argument("--skip-aggregate", action="store_true",
                        help="Skip writing combined metrics/summary files; useful for chunked SLURM jobs")
    args = parser.parse_args()

    if min(args.d_model, args.n_heads, args.n_layers, args.dim_feedforward) < 1:
        parser.error("--d-model, --n-heads, --n-layers, and --dim-feedforward must be positive")
    if min(args.epochs, args.batch_size, args.patience) < 1:
        parser.error("--epochs, --batch-size, and --patience must be positive")
    if args.lr <= 0:
        parser.error("--lr must be positive")
    if args.weight_decay < 0:
        parser.error("--weight-decay must be non-negative")
    if not 0 < args.lr_factor < 1:
        parser.error("--lr-factor must be between 0 and 1")
    if args.lr_patience <= 0:
        parser.error("--lr-patience must be positive")
    if args.min_lr <= 0:
        parser.error("--min-lr must be positive")
    if args.max_genes is not None and args.max_genes <= 0:
        parser.error("--max-genes must be positive")
    if not 0 <= args.dropout < 1:
        parser.error("--dropout must be in [0, 1)")

    # No sinusoidal positional encoding in this variant, so no even-dimension
    # constraint — only the attention head-count constraint applies.
    if args.d_model % args.n_heads != 0:
        print(f"ERROR: --d-model ({args.d_model}) must be evenly divisible by --n-heads ({args.n_heads}).")
        sys.exit(1)

    return args


def check_gpu_available():
    if not torch.cuda.is_available():
        return False, "CUDA not available"
    try:
        device = torch.device("cuda")
        test_tensor = torch.zeros(1, device=device)
        del test_tensor
        torch.cuda.empty_cache()
        return True, f"GPU available: {torch.cuda.get_device_name(0)}"
    except Exception as e:
        return False, f"GPU test failed: {str(e)}"


def current_peak_rss_mb():
    """Return peak resident set size for this Python process in MB."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return float(peak) / 1024.0 if sys.platform != "darwin" else float(peak) / (1024.0 ** 2)


def current_cuda_peak_mb(device):
    if device.type != "cuda" or not torch.cuda.is_available():
        return float("nan")
    return float(torch.cuda.max_memory_allocated(device)) / (1024.0 ** 2)


# ============================================================================
# MODEL
# ============================================================================
class AttentionPooling(nn.Module):
    """Learn one scalar importance score per encoded token, then weighted-sum tokens."""

    def __init__(self, d_model):
        super().__init__()
        self.score = nn.Sequential(
            nn.Linear(d_model, d_model),
            nn.Tanh(),
            nn.Linear(d_model, 1, bias=False),
        )

    def forward(self, encoded):
        weights = torch.softmax(self.score(encoded).squeeze(-1), dim=1)
        pooled = torch.sum(encoded * weights.unsqueeze(-1), dim=1)
        return pooled, weights


class FeatureSetTransformer(nn.Module):
    """Each HVG is a value token with a learned feature-identity embedding.
    No genomic positional encoding is used for expression features."""

    def __init__(self, n_features, d_model=64, n_heads=4, n_layers=2,
                 dim_feedforward=128, dropout=0.1, pooling="mean"):
        super().__init__()
        self.n_features = n_features
        self.pooling = pooling
        self.value_embed = nn.Linear(1, d_model)
        self.feature_embed = nn.Parameter(torch.empty(n_features, d_model))
        nn.init.normal_(self.feature_embed, mean=0.0, std=0.02)
        encoder_layer = nn.TransformerEncoderLayer(
            d_model=d_model, nhead=n_heads, dim_feedforward=dim_feedforward,
            dropout=dropout, batch_first=True, norm_first=True,
        )
        self.encoder = nn.TransformerEncoder(encoder_layer, num_layers=n_layers)
        self.attention_pool = AttentionPooling(d_model) if pooling == "attention" else None
        self.head = nn.Sequential(nn.Linear(d_model, d_model), nn.ReLU(), nn.Linear(d_model, 1))

    def forward(self, x, return_attention=False):
        # x: (batch, n_features)
        tokens = self.value_embed(x.unsqueeze(-1))
        tokens = tokens + self.feature_embed.unsqueeze(0)
        encoded = self.encoder(tokens)
        if self.pooling == "attention":
            pooled, weights = self.attention_pool(encoded)
        else:
            pooled = encoded.mean(dim=1)
            weights = None
        pred = self.head(pooled).squeeze(-1)
        if return_attention:
            return pred, weights
        return pred


# ============================================================================
# DATA
# ============================================================================
def load_gene_data(gene_dir):
    train = pd.read_csv(os.path.join(gene_dir, "train.csv"))
    val = pd.read_csv(os.path.join(gene_dir, "val.csv"))
    test = pd.read_csv(os.path.join(gene_dir, "test.csv"))
    required = {"cell_id", "y"}
    for split_name, frame in (("train", train), ("val", val), ("test", test)):
        missing = required.difference(frame.columns)
        if missing:
            raise ValueError(f"{split_name}.csv is missing required columns: {sorted(missing)}")
        if frame.empty:
            raise ValueError(f"{split_name}.csv contains no rows")
    feature_cols = [c for c in train.columns if c not in ("cell_id", "y")]
    if not feature_cols:
        raise ValueError("No predictor feature columns were found")
    for split_name, frame in (("val", val), ("test", test)):
        split_features = [c for c in frame.columns if c not in ("cell_id", "y")]
        if split_features != feature_cols:
            raise ValueError(f"{split_name}.csv feature columns/order do not match train.csv")
    return train, val, test, feature_cols


def predict_in_batches(model, features, batch_size):
    predictions = []
    for start in range(0, features.shape[0], batch_size):
        predictions.append(model(features[start:start + batch_size]))
    return torch.cat(predictions, dim=0)


def summarize_attention_weights(model, features, feature_cols, batch_size):
    if getattr(model, "pooling", None) != "attention":
        return None
    weights = []
    for start in range(0, features.shape[0], batch_size):
        _, batch_weights = model(features[start:start + batch_size], return_attention=True)
        weights.append(batch_weights.detach().cpu())
    weights = torch.cat(weights, dim=0).numpy()
    return pd.DataFrame({"Feature": feature_cols, "Mean_Attention": weights.mean(axis=0)})


def scale_min_max(X_train, X_val, X_test):
    """Same min-max scaling convention as scale_mm() in the R model scripts —
    fit on train only, applied to val/test, zero-variance columns set to 0."""
    mins = X_train.min(axis=0)
    maxs = X_train.max(axis=0)
    ranges = maxs - mins
    zero_var = ranges == 0
    ranges = np.where(zero_var, 1.0, ranges)

    def apply(X):
        Xs = (X - mins) / ranges
        Xs[:, zero_var] = 0.0
        return Xs

    return apply(X_train), apply(X_val), apply(X_test), mins, ranges, zero_var


# ============================================================================
# METRICS (same definitions as the R model scripts' rmse()/r2()/sp()/pe())
# ============================================================================
def compute_metrics(y_true, y_pred):
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    rmse = float(np.sqrt(np.mean((y_true - y_pred) ** 2)))
    ss_res = np.sum((y_true - y_pred) ** 2)
    ss_tot = np.sum((y_true - y_true.mean()) ** 2)
    r2 = float(1 - ss_res / ss_tot) if ss_tot > 0 else float("nan")
    pearson = float(stats.pearsonr(y_true, y_pred)[0]) if len(y_true) > 1 else float("nan")
    spearman = float(stats.spearmanr(y_true, y_pred)[0]) if len(y_true) > 1 else float("nan")
    return {"RMSE": rmse, "R2": r2, "Pearson": pearson, "Spearman": spearman}


# ============================================================================
# TRAIN ONE GENE
# ============================================================================
def train_one_gene(gene_name, gene_dir, output_dir, args, device):
    gene_wall_start = time.time()
    gene_cpu_start = time.process_time()
    if device.type == "cuda" and torch.cuda.is_available():
        torch.cuda.reset_peak_memory_stats(device)

    print(f"\n=== Processing Gene: {gene_name} ===")
    train_df, val_df, test_df, feature_cols = load_gene_data(gene_dir)
    n_features = len(feature_cols)
    print(f"  Features: {n_features} HVG tokens (no positional encoding) | "
          f"Train: {len(train_df)} cells, Val: {len(val_df)} cells, Test: {len(test_df)} cells")

    X_train_raw = train_df[feature_cols].to_numpy(dtype=np.float32)
    X_val_raw = val_df[feature_cols].to_numpy(dtype=np.float32)
    X_test_raw = test_df[feature_cols].to_numpy(dtype=np.float32)
    y_train = train_df["y"].to_numpy(dtype=np.float32)
    y_val = val_df["y"].to_numpy(dtype=np.float32)
    y_test = test_df["y"].to_numpy(dtype=np.float32)

    for array_name, values in (
        ("X_train", X_train_raw), ("X_val", X_val_raw), ("X_test", X_test_raw),
        ("y_train", y_train), ("y_val", y_val), ("y_test", y_test),
    ):
        if not np.isfinite(values).all():
            raise ValueError(f"{array_name} contains NA, NaN, or infinite values")

    X_train, X_val, X_test, mins, ranges, zero_var = scale_min_max(X_train_raw, X_val_raw, X_test_raw)

    y_mu = float(y_train.mean())
    y_sd = float(y_train.std())
    if not np.isfinite(y_sd) or y_sd == 0:
        y_sd = 1.0
    y_train_s = (y_train - y_mu) / y_sd
    y_val_s = (y_val - y_mu) / y_sd

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    model = FeatureSetTransformer(
        n_features, d_model=args.d_model, n_heads=args.n_heads, n_layers=args.n_layers,
        dim_feedforward=args.dim_feedforward, dropout=args.dropout, pooling=args.pooling,
    ).to(device)
    decay_params, no_decay_params = [], []
    for name, param in model.named_parameters():
        if param.ndim <= 1 or name.endswith(".bias"):
            no_decay_params.append(param)  # LayerNorm weight/bias, Linear biases
        else:
            decay_params.append(param)      # Linear weights + feature_embed table
    optimizer = torch.optim.AdamW(
        [
            {"params": decay_params, "weight_decay": args.weight_decay},
            {"params": no_decay_params, "weight_decay": 0.0},
        ],
        lr=args.lr,
    )
    scheduler = None
    if args.lr_scheduler == "plateau":
        scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(
            optimizer,
            mode="min",
            factor=args.lr_factor,
            patience=args.lr_patience,
            min_lr=args.min_lr,
        )
    loss_fn = nn.MSELoss()

    X_train_t = torch.from_numpy(X_train).to(device)
    y_train_t = torch.from_numpy(y_train_s).to(device)
    X_val_t = torch.from_numpy(X_val).to(device)
    y_val_t = torch.from_numpy(y_val_s).to(device)
    X_test_t = torch.from_numpy(X_test).to(device)

    n_train = X_train_t.shape[0]
    best_val_loss = float("inf")
    best_state = None
    best_epoch = -1
    epochs_without_improvement = 0

    print("  -> Training Transformer...")
    for epoch in range(args.epochs):
        model.train()
        perm = torch.randperm(n_train, device=device)
        for start in range(0, n_train, args.batch_size):
            idx = perm[start:start + args.batch_size]
            optimizer.zero_grad()
            pred = model(X_train_t[idx])
            loss = loss_fn(pred, y_train_t[idx])
            loss.backward()
            optimizer.step()

        model.eval()
        with torch.no_grad():
            val_pred = predict_in_batches(model, X_val_t, args.batch_size)
            val_loss = loss_fn(val_pred, y_val_t).item()
        if scheduler is not None:
            scheduler.step(val_loss)

        if val_loss < best_val_loss - 1e-6:
            best_val_loss = val_loss
            best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
            best_epoch = epoch
            epochs_without_improvement = 0
        else:
            epochs_without_improvement += 1
            if epochs_without_improvement >= args.patience:
                print(f"  Early stopping at epoch {epoch} (best epoch: {best_epoch}, best val loss: {best_val_loss:.4f})")
                break

    if best_state is None:
        raise RuntimeError("Training never produced a finite validation loss")
    model.load_state_dict(best_state)
    print(f"  done (best_epoch={best_epoch})")

    model.eval()
    with torch.no_grad():
        pred_train = predict_in_batches(model, X_train_t, args.batch_size).cpu().numpy()
        pred_val = predict_in_batches(model, X_val_t, args.batch_size).cpu().numpy()
        pred_test = predict_in_batches(model, X_test_t, args.batch_size).cpu().numpy()

    pred_train = pred_train * y_sd + y_mu
    pred_val = pred_val * y_sd + y_mu
    pred_test = pred_test * y_sd + y_mu

    # ---- Metrics (same schema as 10_xgboost_model.R's / resnet_model.py's metrics.csv) ----
    rows = []
    for split_name, y_true, y_pred in [("Train", y_train, pred_train),
                                        ("Val", y_val, pred_val),
                                        ("Test", y_test, pred_test)]:
        m = compute_metrics(y_true, y_pred)
        rows.append({"Model": "Transformer", "Split": split_name, **m,
                     "Gene": gene_name, "GeneSet": args.gene_set,
                     "N_Features": n_features, "Best_Epoch": best_epoch})
    metrics_df = pd.DataFrame(rows)

    gene_output_dir = os.path.join(output_dir, gene_name)
    os.makedirs(gene_output_dir, exist_ok=True)
    metrics_df.to_csv(os.path.join(gene_output_dir, "metrics.csv"), index=False)
    resource_df = pd.DataFrame([{
        "Sample": args.sample_name,
        "Gene": gene_name,
        "GeneSet": args.gene_set,
        "Model": "Transformer",
        "Timing_Scope": "train_predict_save",
        "Wall_Seconds": time.time() - gene_wall_start,
        "Process_CPU_Seconds": time.process_time() - gene_cpu_start,
        "Max_RSS_MB": current_peak_rss_mb(),
        "Peak_CUDA_Allocated_MB": current_cuda_peak_mb(device),
        "N_Features": n_features,
        "N_Train": len(train_df),
        "N_Validation": len(val_df),
        "N_Test": len(test_df),
        "Device": str(device),
        "Recorded_At": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }])
    resource_df.to_csv(os.path.join(gene_output_dir, "model_resource_usage.csv"), index=False)

    pd.DataFrame({"Cell_ID": train_df["cell_id"], "Actual": y_train, "Transformer": pred_train}).to_csv(
        os.path.join(gene_output_dir, "predictions_train.csv"), index=False)
    pd.DataFrame({"Cell_ID": val_df["cell_id"], "Actual": y_val, "Transformer": pred_val}).to_csv(
        os.path.join(gene_output_dir, "predictions_val.csv"), index=False)
    pd.DataFrame({"Cell_ID": test_df["cell_id"], "Actual": y_test, "Transformer": pred_test}).to_csv(
        os.path.join(gene_output_dir, "predictions_test.csv"), index=False)

    if args.pooling == "attention":
        attention_frames = []
        for split_name, tensor in (("Train", X_train_t), ("Val", X_val_t), ("Test", X_test_t)):
            attn = summarize_attention_weights(model, tensor, feature_cols, args.batch_size)
            if attn is not None:
                attn.insert(0, "Split", split_name)
                attention_frames.append(attn)
        if attention_frames:
            pd.concat(attention_frames, ignore_index=True).to_csv(
                os.path.join(gene_output_dir, "attention_pooling_weights.csv"), index=False
            )

    if args.save_model:
        torch.save(model.state_dict(), os.path.join(gene_output_dir, "transformer_model.pt"))
        metadata = {
            "sample_name": args.sample_name, "gene_name": gene_name, "gene_set": args.gene_set,
            "best_epoch": best_epoch, "best_val_loss": best_val_loss, "seed": args.seed,
            "hyperparameters": {
                "d_model": args.d_model, "n_heads": args.n_heads, "n_layers": args.n_layers,
                "dim_feedforward": args.dim_feedforward, "dropout": args.dropout,
                "pooling": args.pooling,
                "lr": args.lr, "weight_decay": args.weight_decay,
                "lr_scheduler": args.lr_scheduler, "lr_factor": args.lr_factor,
                "lr_patience": args.lr_patience, "min_lr": args.min_lr,
                "batch_size": args.batch_size, "patience": args.patience,
            },
            "preprocessing": {
                "feature_names": feature_cols,
                "mins": mins.tolist(), "ranges": ranges.tolist(), "zero_variance": zero_var.tolist(),
                "target_mean": y_mu, "target_std": y_sd,
            },
        }
        with open(os.path.join(gene_output_dir, "transformer_model_metadata.json"), "w") as f:
            json.dump(metadata, f, indent=2)

    print(f"  Saved outputs to: {gene_output_dir}")
    return metrics_df


# ============================================================================
# AGGREGATE (same shape as the R scripts' / resnet_model.py's aggregate_results())
# ============================================================================
def aggregate_results(all_metrics, statuses, output_dir):
    if all_metrics:
        combined = pd.concat(all_metrics, ignore_index=True)
        combined.to_csv(os.path.join(output_dir, "all_genes_combined_metrics.csv"), index=False)
        print(f"  Saved combined metrics for {combined['Gene'].nunique()} genes")

        summary = (
            combined.groupby(["Model", "Split"])
            .agg(N_Genes=("Gene", "nunique"), Median_R2=("R2", "median"), Median_RMSE=("RMSE", "median"),
                 Median_Pearson=("Pearson", "median"), Median_Spearman=("Spearman", "median"),
                 Mean_R2=("R2", "mean"), SD_R2=("R2", "std"))
            .reset_index()
        )
        summary.to_csv(os.path.join(output_dir, "summary_statistics.csv"), index=False)

        print("\nPerformance Summary (Test Set, median-based):")
        print(summary[summary["Split"] == "Test"].to_string(index=False))

    status_df = pd.DataFrame(statuses)
    status_df.to_csv(os.path.join(output_dir, "processing_status.csv"), index=False)
    n_success = (status_df["Status"] == "success").sum()
    print(f"\nProcessing Summary: {n_success} succeeded, {len(status_df) - n_success} failed")


# ============================================================================
# MAIN
# ============================================================================
def main():
    args = get_args()
    if args.gene_set is None:
        args.gene_set = os.path.basename(os.path.normpath(args.input_dir))

    print()
    print("=" * 70)
    print("STEP 130: Model Training (Transformer, native PyTorch, RNA-only)")
    print("=" * 70)

    gpu_ok, gpu_msg = check_gpu_available()
    use_gpu = gpu_ok and not args.use_cpu
    device = torch.device("cuda" if use_gpu else "cpu")
    print(f"\nDevice: {device} ({gpu_msg})")
    print(f"Input directory: {args.input_dir}")
    print(f"Output directory: {args.output_dir}")

    if not os.path.isdir(args.input_dir):
        print(f"ERROR: Input directory not found: {args.input_dir}")
        print("Run R/11_export_features_for_pytorch.R first.")
        sys.exit(1)

    if args.genes:
        gene_names = [g.strip() for g in args.genes.split(",") if g.strip()]
        missing = [g for g in gene_names if not os.path.isdir(os.path.join(args.input_dir, g))]
        if missing:
            print(f"ERROR: requested gene(s) not found in {args.input_dir}: {', '.join(missing)}")
            sys.exit(1)
    else:
        gene_names = sorted(
            d for d in os.listdir(args.input_dir)
            if os.path.isdir(os.path.join(args.input_dir, d))
        )

    if args.max_genes is not None:
        gene_names = gene_names[:args.max_genes]
        print(f"Filtered to first {len(gene_names)} genes by --max-genes")

    if not gene_names:
        print(f"ERROR: no gene subfolders found in {args.input_dir}")
        sys.exit(1)

    print(f"\nProcessing {len(gene_names)} gene(s)...")
    os.makedirs(args.output_dir, exist_ok=True)

    all_metrics = []
    statuses = []
    start_time = time.time()
    for gene_name in gene_names:
        gene_dir = os.path.join(args.input_dir, gene_name)
        try:
            metrics_df = train_one_gene(gene_name, gene_dir, args.output_dir, args, device)
            all_metrics.append(metrics_df)
            statuses.append({"Gene": gene_name, "Status": "success", "Error": None,
                             "GeneSet": args.gene_set})
        except Exception as e:
            print(f"  FAILED: {gene_name}: {e}")
            statuses.append({"Gene": gene_name, "Status": "failed", "Error": str(e),
                             "GeneSet": args.gene_set})

    elapsed = time.time() - start_time
    print(f"\nCompleted processing {len(gene_names)} genes in {elapsed:.1f} seconds "
          f"({len(gene_names) / elapsed:.2f} genes/sec)")

    if args.skip_aggregate:
        print("\nSkipping aggregate output because --skip-aggregate was set.")
    else:
        print("\n=== Aggregating results ===")
        aggregate_results(all_metrics, statuses, args.output_dir)

    n_failed = sum(status["Status"] != "success" for status in statuses)
    if n_failed:
        print(f"ERROR: Transformer failed for {n_failed} gene(s). See processing_status.csv for details.")
        sys.exit(1)

    print()
    print("=" * 70)
    print("STEP 130 COMPLETE - Transformer training finished")
    print("=" * 70)
    print(f"\nOutput directory: {args.output_dir}\n")


if __name__ == "__main__":
    main()
