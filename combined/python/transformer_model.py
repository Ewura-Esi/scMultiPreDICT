#!/usr/bin/env python3
# ============================================================================
# Step_130: Gene Expression Prediction - Transformer (native PyTorch, Combined)
# ============================================================================
# Supports two fusion architectures behind one CLI flag, so both can be run
# and compared with everything else (token formation, standardization,
# optimizer, pooling-before-head) held identical:
#
#   --fusion-mode unified    HVG and peak tokens share ONE encoder stack;
#                             self-attention can mix across modalities.
#   --fusion-mode two_tower  HVG tokens and peak tokens go through SEPARATE
#                             encoder stacks; modalities only ever meet after
#                             each is pooled, right before the prediction head.
#
# Token formation reuses the already-validated per-arm patterns exactly:
#   HVG tokens:  value_embed_hvg(x)  + learned per-slot identity embedding
#   Peak tokens: value_embed_peak(x) + fixed sinusoidal encoding of
#                Strand_Aware_Distance_To_TSS
#
# unified mode additionally adds a learned modality embedding to every token
# before the joint encoder, since nothing else in a shared sequence would
# otherwise tell self-attention which token type it is seeing.
#
# Pooling is mean-per-modality then concatenate in BOTH modes (not one global
# mean over all tokens), so a gene with many more HVGs than peaks does not have
# its pooled vector numerically dominated by whichever modality has more tokens.
#
# NOTE ON COMPARABILITY: two_tower has a separate encoder stack per modality,
# so at equal --n-layers it has roughly 2x the encoder parameters of unified.
# Interpret unified-vs-two_tower comparisons with that capacity difference in
# mind, not purely as "cross-modal attention helped/hurt".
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
    parser = argparse.ArgumentParser(description="Train a feature-token transformer per gene (Combined RNA+ATAC)")
    parser.add_argument("--input-dir", type=str, required=True,
                        help="Directory of per-gene exports from 11_export_features_for_pytorch.R")
    parser.add_argument("--output-dir", type=str, required=True,
                        help="Directory to write per-gene results")
    parser.add_argument("--sample-name", type=str, default="sample")
    parser.add_argument("--gene-set", type=str, default=None,
                        help="Label recorded in metrics.csv (default: basename of --input-dir)")
    parser.add_argument("--genes", type=str, default=None,
                        help="Comma-separated gene names to process (default: every subfolder found)")
    parser.add_argument("--fusion-mode", type=str, default="unified", choices=["unified", "two_tower"],
                        help="unified: one shared encoder with cross-modal attention; "
                             "two_tower: separate modality encoders fused after pooling")
    parser.add_argument("--d-model", type=int, default=64, help="Token embedding dimension (must be even)")
    parser.add_argument("--n-heads", type=int, default=4)
    parser.add_argument("--n-layers", type=int, default=2,
                        help="Layers per encoder stack; two_tower uses this many per tower")
    parser.add_argument("--dim-feedforward", type=int, default=128)
    parser.add_argument("--dropout", type=float, default=0.1)
    parser.add_argument("--pooling", choices=["mean", "attention"], default="mean",
                        help="Modality-wise token pooling after the Transformer encoder(s). 'attention' saves per-feature attention summaries.")
    parser.add_argument("--epochs", type=int, default=200, help="Max epochs (early stopping usually stops sooner)")
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument("--lr", type=float, default=1e-3)
    parser.add_argument("--weight-decay", type=float, default=1e-4,
                        help="AdamW weight decay, applied only to weight matrices/embeddings (not biases/LayerNorm)")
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
    if not 0 <= args.dropout < 1:
        parser.error("--dropout must be in [0, 1)")

    if args.d_model % 2 != 0:
        print(f"NOTE: --d-model {args.d_model} is odd; sinusoidal positional encoding needs an even "
              f"dimension. Rounding up to {args.d_model + 1}.")
        args.d_model += 1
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
# POSITIONAL ENCODING
# ============================================================================
def compute_positions_and_pe(metadata_df, peak_cols, d_model):
    """Build sinusoidal positional encodings for peak tokens only, using true
    strand-aware distance to the target-gene TSS. HVG columns never pass
    through this function.

    Returns:
        peak_pe: (n_peak, d_model) float32 array
        position_metadata: dict with raw distances and scaling details
    """
    required = {"Feature", "Strand_Aware_Distance_To_TSS"}
    missing_cols = required.difference(metadata_df.columns)
    if missing_cols:
        raise ValueError(
            "feature_metadata.csv is missing true TSS positional columns: "
            f"{sorted(missing_cols)}. Rerun Step 04, then Step 11 export."
        )

    n_peak = len(peak_cols)
    meta = metadata_df.set_index("Feature")

    distances = np.zeros(n_peak, dtype=np.float64)
    missing = []
    for i, feat in enumerate(peak_cols):
        if feat in meta.index and pd.notna(meta.loc[feat, "Strand_Aware_Distance_To_TSS"]):
            distances[i] = float(meta.loc[feat, "Strand_Aware_Distance_To_TSS"])
        else:
            missing.append(feat)
    if missing:
        raise ValueError(
            f"{len(missing)} peak feature(s) have no Strand_Aware_Distance_To_TSS in "
            f"feature_metadata.csv: {missing[:5]}"
            + (" ..." if len(missing) > 5 else "")
        )

    scale = np.max(np.abs(distances))
    scale = scale if scale > 0 else 1.0
    scaled_pos = distances / scale * 1000.0

    div_term = np.exp(np.arange(0, d_model, 2) * (-np.log(10000.0) / d_model))
    n_sin = len(div_term)
    peak_pe = np.zeros((n_peak, d_model), dtype=np.float32)
    peak_pe[:, 0::2] = np.sin(scaled_pos[:, None] * div_term[None, :])
    peak_pe[:, 1::2] = np.cos(scaled_pos[:, None] * div_term[None, :n_sin])

    position_metadata = {
        "source_column": "Strand_Aware_Distance_To_TSS",
        "scaling": "scaled_position = Strand_Aware_Distance_To_TSS / max_abs_distance * 1000",
        "max_abs_distance": float(scale),
        "scaled_range": [-1000.0, 1000.0],
        "peak_features": list(peak_cols),
        "strand_aware_distance_to_tss": distances.tolist(),
        "scaled_position": scaled_pos.tolist(),
    }

    return peak_pe, position_metadata


def make_encoder_layer(d_model, n_heads, dim_feedforward, dropout):
    return nn.TransformerEncoderLayer(
        d_model=d_model, nhead=n_heads, dim_feedforward=dim_feedforward,
        dropout=dropout, batch_first=True, norm_first=True,
    )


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


# ============================================================================
# MODEL
# ============================================================================
class CombinedTransformer(nn.Module):
    """HVG tokens use learned per-slot identity embeddings. Peak tokens use
    fixed sinusoidal distance-to-TSS encodings. unified mode runs both token
    sets through one shared encoder with modality embeddings; two_tower mode
    runs separate modality encoders and fuses only after modality-wise pooling.
    """

    def __init__(self, n_hvg, peak_pe, fusion_mode="unified", d_model=64, n_heads=4,
                 n_layers=2, dim_feedforward=128, dropout=0.1, pooling="mean"):
        super().__init__()
        self.fusion_mode = fusion_mode
        self.pooling = pooling
        self.n_hvg = n_hvg
        self.n_peak = peak_pe.shape[0]

        self.value_embed_hvg = nn.Linear(1, d_model)
        self.hvg_feature_embed = nn.Parameter(torch.empty(n_hvg, d_model))
        nn.init.normal_(self.hvg_feature_embed, mean=0.0, std=0.02)

        self.value_embed_peak = nn.Linear(1, d_model)
        self.register_buffer("peak_pe", torch.from_numpy(peak_pe))

        if fusion_mode == "unified":
            self.modality_embed = nn.Parameter(torch.empty(2, d_model))  # [0]=hvg, [1]=peak
            nn.init.normal_(self.modality_embed, mean=0.0, std=0.02)
            self.encoder = nn.TransformerEncoder(
                make_encoder_layer(d_model, n_heads, dim_feedforward, dropout),
                num_layers=n_layers,
            )
        elif fusion_mode == "two_tower":
            self.hvg_encoder = nn.TransformerEncoder(
                make_encoder_layer(d_model, n_heads, dim_feedforward, dropout),
                num_layers=n_layers,
            )
            self.peak_encoder = nn.TransformerEncoder(
                make_encoder_layer(d_model, n_heads, dim_feedforward, dropout),
                num_layers=n_layers,
            )
        else:
            raise ValueError(f"Unknown fusion_mode: {fusion_mode}")

        self.hvg_attention_pool = AttentionPooling(d_model) if pooling == "attention" else None
        self.peak_attention_pool = AttentionPooling(d_model) if pooling == "attention" else None

        self.head = nn.Sequential(
            nn.Linear(d_model * 2, d_model),
            nn.ReLU(),
            nn.Linear(d_model, 1),
        )

    def forward(self, x_hvg, x_peak, return_attention=False):
        hvg_tokens = self.value_embed_hvg(x_hvg.unsqueeze(-1)) + self.hvg_feature_embed.unsqueeze(0)
        peak_tokens = self.value_embed_peak(x_peak.unsqueeze(-1)) + self.peak_pe.unsqueeze(0)

        if self.fusion_mode == "unified":
            hvg_tokens = hvg_tokens + self.modality_embed[0]
            peak_tokens = peak_tokens + self.modality_embed[1]
            joint = torch.cat([hvg_tokens, peak_tokens], dim=1)
            encoded = self.encoder(joint)
            encoded_hvg = encoded[:, :self.n_hvg, :]
            encoded_peak = encoded[:, self.n_hvg:, :]
        else:
            encoded_hvg = self.hvg_encoder(hvg_tokens)
            encoded_peak = self.peak_encoder(peak_tokens)

        if self.pooling == "attention":
            pooled_hvg, hvg_weights = self.hvg_attention_pool(encoded_hvg)
            pooled_peak, peak_weights = self.peak_attention_pool(encoded_peak)
        else:
            pooled_hvg = encoded_hvg.mean(dim=1)
            pooled_peak = encoded_peak.mean(dim=1)
            hvg_weights = None
            peak_weights = None

        pooled = torch.cat([pooled_hvg, pooled_peak], dim=1)
        pred = self.head(pooled).squeeze(-1)
        if return_attention:
            return pred, {"hvg": hvg_weights, "atac": peak_weights}
        return pred


# ============================================================================
# DATA
# ============================================================================
def load_gene_data(gene_dir):
    train = pd.read_csv(os.path.join(gene_dir, "train.csv"))
    val = pd.read_csv(os.path.join(gene_dir, "val.csv"))
    test = pd.read_csv(os.path.join(gene_dir, "test.csv"))
    metadata = pd.read_csv(os.path.join(gene_dir, "feature_metadata.csv"))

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

    required_meta = {"Feature", "Feature_Type"}
    missing_meta = required_meta.difference(metadata.columns)
    if missing_meta:
        raise ValueError(f"feature_metadata.csv is missing required columns: {sorted(missing_meta)}")

    meta_indexed = metadata.set_index("Feature")
    hvg_cols, peak_cols = [], []
    for col in feature_cols:
        if col not in meta_indexed.index:
            raise ValueError(f"Feature '{col}' not found in feature_metadata.csv")
        ftype = str(meta_indexed.loc[col, "Feature_Type"]).lower()
        if ftype == "hvg":
            hvg_cols.append(col)
        elif ftype in {"peak", "bin", "atac_bin"}:
            peak_cols.append(col)
        else:
            raise ValueError(
                f"Feature '{col}' has unrecognized Feature_Type '{ftype}' "
                "(expected 'hvg', 'peak', 'bin', or 'atac_bin')"
            )

    if not hvg_cols or not peak_cols:
        raise ValueError(
            f"Combined model requires both HVG and peak features for this gene; "
            f"got {len(hvg_cols)} HVG and {len(peak_cols)} ATAC"
        )

    return train, val, test, metadata, feature_cols, hvg_cols, peak_cols


def predict_in_batches(model, x_hvg, x_peak, batch_size):
    predictions = []
    n = x_hvg.shape[0]
    for start in range(0, n, batch_size):
        end = start + batch_size
        predictions.append(model(x_hvg[start:end], x_peak[start:end]))
    return torch.cat(predictions, dim=0)


def summarize_attention_weights(model, x_hvg, x_peak, hvg_cols, peak_cols, batch_size):
    if getattr(model, "pooling", None) != "attention":
        return None
    hvg_weights, peak_weights = [], []
    n = x_hvg.shape[0]
    for start in range(0, n, batch_size):
        end = start + batch_size
        _, batch_weights = model(x_hvg[start:end], x_peak[start:end], return_attention=True)
        hvg_weights.append(batch_weights["hvg"].detach().cpu())
        peak_weights.append(batch_weights["atac"].detach().cpu())
    hvg_weights = torch.cat(hvg_weights, dim=0).numpy()
    peak_weights = torch.cat(peak_weights, dim=0).numpy()
    return pd.concat([
        pd.DataFrame({"Modality": "hvg", "Feature": hvg_cols, "Mean_Attention": hvg_weights.mean(axis=0)}),
        pd.DataFrame({"Modality": "atac", "Feature": peak_cols, "Mean_Attention": peak_weights.mean(axis=0)}),
    ], ignore_index=True)


def scale_min_max(X_train, X_val, X_test):
    """Fit min-max scaling on train only and apply to val/test."""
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
# METRICS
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
    train_df, val_df, test_df, metadata_df, feature_cols, hvg_cols, peak_cols = load_gene_data(gene_dir)
    n_hvg, n_peak = len(hvg_cols), len(peak_cols)
    print(f"  Features: {n_hvg} HVG + {n_peak} ATAC (fusion_mode={args.fusion_mode}) | "
          f"Train: {len(train_df)} cells, Val: {len(val_df)} cells, Test: {len(test_df)} cells")

    peak_pe, position_metadata = compute_positions_and_pe(metadata_df, peak_cols, args.d_model)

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

    hvg_idx = [feature_cols.index(c) for c in hvg_cols]
    peak_idx = [feature_cols.index(c) for c in peak_cols]

    y_mu = float(y_train.mean())
    y_sd = float(y_train.std())
    if not np.isfinite(y_sd) or y_sd == 0:
        y_sd = 1.0
    y_train_s = (y_train - y_mu) / y_sd
    y_val_s = (y_val - y_mu) / y_sd

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    model = CombinedTransformer(
        n_hvg, peak_pe, fusion_mode=args.fusion_mode, d_model=args.d_model, n_heads=args.n_heads,
        n_layers=args.n_layers, dim_feedforward=args.dim_feedforward, dropout=args.dropout, pooling=args.pooling,
    ).to(device)

    decay_params, no_decay_params = [], []
    for name, param in model.named_parameters():
        if param.ndim <= 1 or name.endswith(".bias"):
            no_decay_params.append(param)
        else:
            decay_params.append(param)
    optimizer = torch.optim.AdamW(
        [
            {"params": decay_params, "weight_decay": args.weight_decay},
            {"params": no_decay_params, "weight_decay": 0.0},
        ],
        lr=args.lr,
    )
    loss_fn = nn.MSELoss()

    X_train_hvg_t = torch.from_numpy(X_train[:, hvg_idx]).to(device)
    X_train_peak_t = torch.from_numpy(X_train[:, peak_idx]).to(device)
    y_train_t = torch.from_numpy(y_train_s).to(device)
    X_val_hvg_t = torch.from_numpy(X_val[:, hvg_idx]).to(device)
    X_val_peak_t = torch.from_numpy(X_val[:, peak_idx]).to(device)
    y_val_t = torch.from_numpy(y_val_s).to(device)
    X_test_hvg_t = torch.from_numpy(X_test[:, hvg_idx]).to(device)
    X_test_peak_t = torch.from_numpy(X_test[:, peak_idx]).to(device)

    n_train = X_train_hvg_t.shape[0]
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
            pred = model(X_train_hvg_t[idx], X_train_peak_t[idx])
            loss = loss_fn(pred, y_train_t[idx])
            loss.backward()
            optimizer.step()

        model.eval()
        with torch.no_grad():
            val_pred = predict_in_batches(model, X_val_hvg_t, X_val_peak_t, args.batch_size)
            val_loss = loss_fn(val_pred, y_val_t).item()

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
        pred_train = predict_in_batches(model, X_train_hvg_t, X_train_peak_t, args.batch_size).cpu().numpy()
        pred_val = predict_in_batches(model, X_val_hvg_t, X_val_peak_t, args.batch_size).cpu().numpy()
        pred_test = predict_in_batches(model, X_test_hvg_t, X_test_peak_t, args.batch_size).cpu().numpy()

    pred_train = pred_train * y_sd + y_mu
    pred_val = pred_val * y_sd + y_mu
    pred_test = pred_test * y_sd + y_mu

    rows = []
    for split_name, y_true, y_pred in [
        ("Train", y_train, pred_train),
        ("Val", y_val, pred_val),
        ("Test", y_test, pred_test),
    ]:
        m = compute_metrics(y_true, y_pred)
        rows.append({
            "Model": f"Transformer_{args.fusion_mode}",
            "Split": split_name,
            **m,
            "Gene": gene_name,
            "GeneSet": args.gene_set,
            "N_Features": len(feature_cols),
            "N_HVG_Features": n_hvg,
            "N_Peak_Features": n_peak,
            "Best_Epoch": best_epoch,
        })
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
        for split_name, hvg_tensor, peak_tensor in (
            ("Train", X_train_hvg_t, X_train_peak_t),
            ("Val", X_val_hvg_t, X_val_peak_t),
            ("Test", X_test_hvg_t, X_test_peak_t),
        ):
            attn = summarize_attention_weights(model, hvg_tensor, peak_tensor, hvg_cols, peak_cols, args.batch_size)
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
            "sample_name": args.sample_name,
            "gene_name": gene_name,
            "gene_set": args.gene_set,
            "fusion_mode": args.fusion_mode,
            "best_epoch": best_epoch,
            "best_val_loss": best_val_loss,
            "seed": args.seed,
            "hyperparameters": {
                "d_model": args.d_model,
                "n_heads": args.n_heads,
                "n_layers": args.n_layers,
                "dim_feedforward": args.dim_feedforward,
                "dropout": args.dropout,
                "pooling": args.pooling,
                "lr": args.lr,
                "weight_decay": args.weight_decay,
                "batch_size": args.batch_size,
                "patience": args.patience,
            },
            "preprocessing": {
                "feature_names": feature_cols,
                "hvg_features": hvg_cols,
                "peak_features": peak_cols,
                "hvg_indices": hvg_idx,
                "peak_indices": peak_idx,
                "mins": mins.tolist(),
                "ranges": ranges.tolist(),
                "zero_variance": zero_var.tolist(),
                "target_mean": y_mu,
                "target_std": y_sd,
            },
            "positional_encoding": position_metadata,
        }
        with open(os.path.join(gene_output_dir, "transformer_model_metadata.json"), "w") as f:
            json.dump(metadata, f, indent=2)

    print(f"  Saved outputs to: {gene_output_dir}")
    return metrics_df


# ============================================================================
# AGGREGATE
# ============================================================================
def aggregate_results(all_metrics, statuses, output_dir):
    if all_metrics:
        combined = pd.concat(all_metrics, ignore_index=True)
        combined.to_csv(os.path.join(output_dir, "all_genes_combined_metrics.csv"), index=False)
        print(f"  Saved combined metrics for {combined['Gene'].nunique()} genes")

        summary = (
            combined.groupby(["Model", "Split"])
            .agg(
                N_Genes=("Gene", "nunique"),
                Median_R2=("R2", "median"),
                Median_RMSE=("RMSE", "median"),
                Median_Pearson=("Pearson", "median"),
                Median_Spearman=("Spearman", "median"),
                Mean_R2=("R2", "mean"),
                SD_R2=("R2", "std"),
            )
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
    print(f"STEP 130: Model Training (Transformer, native PyTorch, Combined, fusion_mode={args.fusion_mode})")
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
            statuses.append({"Gene": gene_name, "Status": "success", "Error": None, "GeneSet": args.gene_set})
        except Exception as e:
            print(f"  FAILED: {gene_name}: {e}")
            statuses.append({"Gene": gene_name, "Status": "failed", "Error": str(e), "GeneSet": args.gene_set})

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
