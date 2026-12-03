# 02_esm2

Two ESM-2 (`esm2_t30_150M_UR50D`) forward passes over the same protein FASTA — this is the GPU-heavy
stage. Needs `01_hmmscan`'s `iso_ids.npy` for row ordering (not its domain output).

## Run

```bash
./run.sh <job_dir> <pep_file> [gpu_id]
```

## Output (written into `<job_dir>`)

- `esm2_pooled.npy` — (N, 640) mean-pooled last-layer embedding, the direct input to PRISM scoring
  (03_prism)
- `esm2_layers/esm2_layer_NN_t30_150M.npy` (NN=01..30) — per-layer mean-pooled embedding, the input
  to the 8-axis projection in 04_analysis

## Notes

- OOM on a small GPU: `compute_esm2_embeddings.py`/`compute_esm2_all_layers_generic.py` auto-retry
  at half batch size once, but if it still fails, lower `--batch_size` by editing this stage's
  `run.sh` (default 64/32).
- CPU-only works (`--gpu` is ignored if no CUDA device is visible) but is far slower — expect
  minutes rather than seconds per hundred isoforms.
