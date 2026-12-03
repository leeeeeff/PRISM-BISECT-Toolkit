#!/usr/bin/env bash
# usage: run.sh <job_dir> <pep_file> [gtf_file]
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
PREPROC="$REPO_ROOT/prism/preprocessing"
PFAM_HMM="$REPO_ROOT/prism/data/pfam/Pfam-A.hmm"
VOCAB="$REPO_ROOT/prism/results_isoform/features/domain_pfam_vocab.txt"

JOB_DIR="${1:?usage: run.sh <job_dir> <pep_file> [gtf_file]}"
PEP_FILE="${2:?usage: run.sh <job_dir> <pep_file> [gtf_file]}"
GTF_FILE="${3:-}"

if [ ! -f "$PFAM_HMM" ]; then
  echo "ERROR: $PFAM_HMM not found — see 01_hmmscan/README.md for the download step." >&2
  exit 1
fi

mkdir -p "$JOB_DIR"

echo "[0/2] parsing input (FASTA headers -> iso_ids.npy, GTF -> gene_names.npy)..."
if [ -n "$GTF_FILE" ]; then
  python "$PREPROC/parse_input_generic.py" --pep "$PEP_FILE" --gtf "$GTF_FILE" --out-dir "$JOB_DIR"
else
  python "$PREPROC/parse_input_generic.py" --pep "$PEP_FILE" --out-dir "$JOB_DIR"
fi

echo "[1/2] hmmscan against Pfam-A (--cut_ga, shared-server-friendly nice/cpu limits)..."
nice -n 10 hmmscan --cut_ga --cpu 4 \
  --domtblout "$JOB_DIR/hmmscan_out.domtblout" \
  "$PFAM_HMM" "$PEP_FILE"

echo "[2/2] domtblout -> domain_matrix.npy (fixed training vocabulary)..."
python "$PREPROC/parse_hmmscan_generic.py" \
  --domtblout "$JOB_DIR/hmmscan_out.domtblout" \
  --iso-ids "$JOB_DIR/iso_ids.npy" \
  --out "$JOB_DIR/domain_matrix.npy" \
  --vocab "$VOCAB"

echo "[Done] 01_hmmscan -> $JOB_DIR/{iso_ids.npy,domain_matrix.npy}"
