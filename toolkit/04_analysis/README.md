# 04_analysis

CPU-only bundle: everything after the two heavy stages (hmmscan, ESM-2) and the retrained scoring
head (PRISM). Turns the 01/02/03 outputs into the app-ready result.

## Run

```bash
./run.sh <job_dir> <pep_file> [gtf_file] [job_name]
```

`gtf_file` must be the same one (or omitted the same way) you passed to `01_hmmscan/run.sh` —
canonical-reference/domain-delta only run when a GTF is present. `job_name` sets the output zip's
filename stem (default: the job directory's own name).

## What each script does

- `apply_axis_projection.py` — projects the 30-layer ESM-2 trajectory onto the fixed 8-axis basis
  (`reports/v20b_pca_interp/`, fit once on muscle-train, applied here unchanged)
- `compute_sequence_covariates_generic.py` — sequence-derived covariates (size, disorder fraction,
  mean hydrophobicity/charge, ...), same definitions the app's own dashboards use
- `build_canonical_reference_generic.py` (GTF only) — per-gene canonical isoform (MANE_Select >
  Ensembl_canonical > APPRIS principal > longest protein)
- `build_domain_delta_generic.py` (GTF only) — domain gain/loss of each isoform relative to its
  gene's canonical isoform
- `finalize_results_generic.py` — assembles everything into `results.json`, then zips the whole
  manifest into `<job_name>_results.zip`

## Output (written into `<job_dir>`)

- `Z_axis.npy`, `covariates.npz`, (GTF only) `canonical_reference.tsv` + `domain_delta.npy`
- `results.json` — per-isoform top-3 GO hits, full GO score row, 8-axis position, covariates
- `<job_name>_results.zip` — **upload this to the Flask app's "Upload your own data" page**
