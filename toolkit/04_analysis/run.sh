#!/usr/bin/env bash
# usage: run.sh <job_dir> <pep_file> [gtf_file] [job_name]
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
PREPROC="$REPO_ROOT/prism/preprocessing"

JOB_DIR="${1:?usage: run.sh <job_dir> <pep_file> [gtf_file] [job_name]}"
PEP_FILE="${2:?usage: run.sh <job_dir> <pep_file> [gtf_file] [job_name]}"
GTF_FILE="${3:-}"
JOB_NAME="${4:-$(basename "$JOB_DIR")}"

echo "[1/4] axis projection (30-layer trajectory -> 8-axis Z, muscle-train-fitted basis)..."
python "$PREPROC/apply_axis_projection.py" \
  --layer-dir "$JOB_DIR/esm2_layers" --out "$JOB_DIR/Z_axis.npy"

echo "[2/4] sequence covariates (size, disorder_frac, hydrophobicity, ...)..."
python "$PREPROC/compute_sequence_covariates_generic.py" \
  --pep "$PEP_FILE" --iso-ids "$JOB_DIR/iso_ids.npy" --out "$JOB_DIR/covariates.npz"

if [ -n "$GTF_FILE" ]; then
  echo "[3/4] canonical reference (MANE_Select > Ensembl_canonical > APPRIS > longest)..."
  python "$PREPROC/build_canonical_reference_generic.py" \
    --gtf "$GTF_FILE" --iso-ids "$JOB_DIR/iso_ids.npy" --gene-names "$JOB_DIR/gene_names.npy" \
    --pep "$PEP_FILE" --out "$JOB_DIR/canonical_reference.tsv"

  echo "[3b/4] domain delta (each isoform vs its gene's canonical isoform)..."
  python "$PREPROC/build_domain_delta_generic.py" \
    --domain-matrix "$JOB_DIR/domain_matrix.npy" --canonical-ref "$JOB_DIR/canonical_reference.tsv" \
    --iso-ids "$JOB_DIR/iso_ids.npy" --gene-ids "$JOB_DIR/gene_names.npy" --out "$JOB_DIR/domain_delta.npy"

  echo "[3c/4] triage index (canonical.json + domains.json -> app's triage ranked-list panel)..."
  python "$PREPROC/build_triage_index_generic.py" --job-dir "$JOB_DIR"
else
  echo "[3-3c/4] skipped (no GTF -> no canonical reference / domain delta / triage index; per-isoform mode only)"
fi

echo "[4/4] finalize -> results.json + upload-ready zip..."
python "$PREPROC/finalize_results_generic.py" --job-dir "$JOB_DIR" --job-name "$JOB_NAME"

echo "[Done] 04_analysis -> $JOB_DIR/${JOB_NAME}_results.zip  <- upload this to the app"
