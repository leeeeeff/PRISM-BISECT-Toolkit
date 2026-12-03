#!/usr/bin/env bash
# usage: run.sh <job_dir> <pep_file> [gpu_id]
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
PREPROC="$REPO_ROOT/prism/preprocessing"

JOB_DIR="${1:?usage: run.sh <job_dir> <pep_file> [gpu_id]}"
PEP_FILE="${2:?usage: run.sh <job_dir> <pep_file> [gpu_id]}"
GPU="${3:-0}"

echo "[1/2] ESM-2 mean-pooled embedding (L30, 640-dim) — feeds 03_prism..."
CUDA_VISIBLE_DEVICES="$GPU" python "$PREPROC/compute_esm2_embeddings.py" \
  --pep_file "$PEP_FILE" --iso_list "$JOB_DIR/iso_ids.npy" \
  --output "$JOB_DIR/esm2_pooled.npy" --gpu 0

echo "[2/2] ESM-2 all 30 layers (per-residue mean-pool per layer) — feeds 04_analysis axis projection..."
CUDA_VISIBLE_DEVICES="$GPU" python "$PREPROC/compute_esm2_all_layers_generic.py" \
  --pep_file "$PEP_FILE" --iso_list "$JOB_DIR/iso_ids.npy" \
  --out_dir "$JOB_DIR/esm2_layers" --gpu 0

echo "[Done] 02_esm2 -> $JOB_DIR/{esm2_pooled.npy,esm2_layers/}"
