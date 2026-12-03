# -*- coding: utf-8 -*-
"""
apply_axis_projection.py
=========================
Applies the saved, muscle-train-fitted 8-axis joint-PCA basis
(reports/v20b_pca_interp/{W_axes_8x640,pca_mean_640,layer_stats_mu,layer_stats_sd}.npy) to a NEW
arbitrary isoform population's 30-layer ESM-2 embeddings. This basis is fit once and only ever
*applied* downstream (interp_v20b_pca_axes.py / v20b_brain_port.py's compute_Z_transform) — this
script exposes that same transform as a standalone, reusable step for a new (non-brain) dataset.

  z_{i,L} = (h_{i,L} - layer_stats_mu[L]) / layer_stats_sd[L]
  Z_{i,L,:} = z_{i,L} @ W_axes.T

실행:
  python apply_axis_projection.py --layer-dir <dir with esm2_layer_NN_t30_150M.npy, NN=01..30> \
    --out Z_new_Nx30x8.npy [--layer-glob 'esm2_layer_{:02d}_t30_150M.npy']
"""
import argparse
from pathlib import Path

import numpy as np

DEFAULT_PCA_DIR = Path(__file__).resolve().parents[2] / 'reports' / 'v20b_pca_interp'
N_LAYERS, EMB_DIM = 30, 640


def apply_projection(traj: np.ndarray, W: np.ndarray, mu: np.ndarray, sd: np.ndarray) -> np.ndarray:
    """traj: (N, 30, 640). Returns Z: (N, 30, 8)."""
    N = traj.shape[0]
    z = (traj - mu[None, :, :]) / sd[None, :, :]
    Z = np.einsum('nld,kd->nlk', z, W).astype(np.float32)
    return Z


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--layer-dir', required=True, help='dir containing per-layer .npy files')
    ap.add_argument('--layer-glob', default='esm2_layer_{:02d}_t30_150M.npy',
                     help='filename pattern within --layer-dir, {{}} = 1-indexed layer number 01..30')
    ap.add_argument('--out', required=True, help='output Z_new_Nx30x8.npy path')
    ap.add_argument('--pca-dir', default=str(DEFAULT_PCA_DIR),
                     help='dir with W_axes_8x640/layer_stats_mu/layer_stats_sd .npy (default: this '
                          'repo\'s reports/v20b_pca_interp)')
    args = ap.parse_args()
    pca_dir = Path(args.pca_dir)

    W = np.load(pca_dir / 'W_axes_8x640.npy')          # (8, 640)
    layer_mu = np.load(pca_dir / 'layer_stats_mu.npy')  # (30, 640)
    layer_sd = np.load(pca_dir / 'layer_stats_sd.npy')  # (30, 640)
    print(f"[1/2] loaded W_axes {W.shape}, layer_stats {layer_mu.shape}/{layer_sd.shape}")

    layer_dir = Path(args.layer_dir)
    arr0 = np.load(layer_dir / args.layer_glob.format(1), mmap_mode='r')
    N = arr0.shape[0]
    traj = np.empty((N, N_LAYERS, EMB_DIM), dtype=np.float32)
    for L in range(1, N_LAYERS + 1):
        p = layer_dir / args.layer_glob.format(L)
        traj[:, L - 1, :] = np.load(p, mmap_mode='r').astype(np.float32)
    print(f"[2/2] loaded trajectory {traj.shape}, applying projection...")

    Z = apply_projection(traj, W, layer_mu, layer_sd)
    np.save(args.out, Z)
    print(f"[Save] {args.out}  Z shape={Z.shape}")


if __name__ == '__main__':
    main()
