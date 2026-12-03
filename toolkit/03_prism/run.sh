#!/usr/bin/env bash
# usage: run.sh <job_dir> [gpu_id] [go_subset]
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
PREPROC="$REPO_ROOT/prism/preprocessing"

JOB_DIR="${1:?usage: run.sh <job_dir> [gpu_id] [go_subset]}"
GPU="${2:-0}"
GO_SUBSET="${3:-}"

EXTRA_ARGS=()
if [ -n "$GO_SUBSET" ]; then
  EXTRA_ARGS+=(--go-subset "$GO_SUBSET")
fi

echo "[1/1] PRISM zero-shot GO scoring (5-seed ensemble head retrained on muscle-train labels)..."
CUDA_VISIBLE_DEVICES="$GPU" python "$PREPROC/score_new_isoforms.py" \
  --embeddings "$JOB_DIR/esm2_pooled.npy" --iso-ids "$JOB_DIR/iso_ids.npy" \
  --out "$JOB_DIR/score_matrix.npy" "${EXTRA_ARGS[@]}"

echo "[Done] 03_prism -> $JOB_DIR/{score_matrix.npy,score_matrix_meta.json}"
