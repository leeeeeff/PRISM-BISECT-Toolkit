# PRISM+BISECT Toolkit — bring-your-own-data preprocessing

External users (e.g. a collaborator on their own GPU server) clone the full DIFFUSE repo, build the
environment here, and run the four stages below **in order** on their own protein FASTA (+ optional
GTF). The output is a single `*_results.zip` that gets uploaded to the PRISM+BISECT Flask app's
"Upload your own data" page — the app itself only does lightweight parsing/visualization on that
zip, not any of the heavy compute (hmmscan / ESM-2 / PRISM scoring happen here, on your own
machine, not on the app's shared server).

This directory is **wrappers + docs only** — the actual scripts it calls live in
`../prism/preprocessing/*_generic.py` (single source of truth; nothing here is a copy, so fixing a
bug there fixes it here too). Each stage's `run.sh` just calls those with the right paths.

## Setup

```bash
cd prism-bisect-toolkit
conda env create -f environment.yml
conda activate prism-bisect-toolkit
```

You also need, once:
- **Pfam-A.hmm** (~1.6GB, not in git) — download from the InterPro/Pfam FTP and place at
  `../prism/data/pfam/Pfam-A.hmm` (see `01_hmmscan/README.md`).
- A GPU (ESM-2 forward passes + the PRISM scoring head; CPU works but is much slower).

## Inputs

- **Protein FASTA** (required): TransDecoder-style headers, e.g. `>MyTx1.p1 ...` — the `.p#` ORF
  suffix is stripped automatically, so plain `>MyTx1` also works.
- **GTF** (optional, `.gtf` or `.gtf.gz`): your own IsoQuant/Bambu transcript annotation. If you
  provide it, you additionally get gene-name matching, a canonical-isoform reference, and
  domain-delta (domain gain/loss vs. the gene's canonical isoform). Without it, you still get GO
  scores + 8-axis position + sequence covariates, just no gene-level comparison.

## Run (in order)

```bash
JOB=result/my_run_001
mkdir -p "$JOB"

01_hmmscan/run.sh   "$JOB" my_data.pep [my_data.gtf]
02_esm2/run.sh      "$JOB" my_data.pep [gpu_id]
03_prism/run.sh     "$JOB" [gpu_id]
04_analysis/run.sh  "$JOB" my_data.pep [my_data.gtf] [job_name]
```

Each stage reads what the previous one wrote into `$JOB` (all by fixed filename — see each stage's
own README). The last stage produces `$JOB/<job_name>_results.zip` — upload that to the app.

### Optional: DTU (differential transcript usage)

If you have >=2 condition quant files (2-column TSV: transcript_id, count/TPM — any quantifier)
and ran with a GTF, run this **before** `04_analysis/run.sh` so `dtu.tsv` gets picked up into the
results zip:

```bash
python "$REPO_ROOT/prism/preprocessing/compute_dtu_generic.py" \
  --condition control=control_quant.tsv --condition disease=disease_quant.tsv \
  --iso-ids "$JOB/iso_ids.npy" --gene-ids "$JOB/gene_names.npy" --out "$JOB/dtu.tsv"
```

Gene-level chi-square, one condition vs. the pooled rest, per condition — same statistic the app's
`/mydata` upload flow uses. Genes with a single isoform, or too little total count
(`--min-total-count`, default 10), are skipped rather than given a degenerate p-value.

## Internal lab users

If you're on the same GPU box as the app and just want to drop a FASTA+GTF and have everything run
automatically end-to-end (no manual stage-by-stage), use the app's existing live-upload path
instead (`prism_app_flask/pipeline/run_upload_pipeline.py`) — this toolkit is for people who do NOT
share that server's GPU/Pfam-A.hmm/PRISM training data and need to run the pipeline on their own
infrastructure.
