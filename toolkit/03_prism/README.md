# 03_prism

**There is no saved PRISM checkpoint anywhere in this codebase.** "Scoring your isoforms" means
retraining a small 5-seed MLP ensemble (Dense 256→128→64→1, ~80 epochs each, seconds on a GPU) fresh
every run, on the fixed muscle-train labels, then predicting zero-shot on your embeddings — the
same honest zero-shot pattern already used for this project's own brain-tissue scores. Your
isoforms are never used to update any weights; nothing about the model changes between runs.

This stage needs the muscle-train assets that already ship with the repo under `prism/data/`
(training embeddings, gene/symbol lists, GO annotations) — nothing to download here.

## Run

```bash
./run.sh <job_dir> [gpu_id] [go_subset]
```

`go_subset` is optional, comma-separated GO ids (e.g. `GO:0007204,GO:0006096`) to score only a
handful of terms for a quick sanity check instead of all 18 production BP terms.

## Output (written into `<job_dir>`)

- `score_matrix.npy` — (N isoforms, ≤18 GO terms) predicted probability
- `score_matrix_meta.json` — which GO terms/names are in each column

## Runtime

~5 seeds × 18 GO terms × 80 epochs each on ~640-dim inputs — expect low single-digit minutes on a
GPU for a few hundred isoforms; CPU works but is much slower.
