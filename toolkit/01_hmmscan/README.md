# 01_hmmscan

Domain annotation: your protein FASTA against Pfam-A, producing a fixed-vocabulary binary domain
presence matrix (same 512-column vocabulary the production model was trained against, so your
domain calls are directly comparable to the app's own data).

## One-time setup: Pfam-A.hmm

Not included in git (~1.6GB). Download and press it once:

```bash
mkdir -p ../../prism/data/pfam
cd ../../prism/data/pfam
wget https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
gunzip Pfam-A.hmm.gz
hmmpress Pfam-A.hmm
```

## Input

- `--pep`: protein FASTA (required)
- `--gtf`: your GTF/.gtf.gz (optional — enables gene-name matching for later stages)

## Run

```bash
./run.sh <job_dir> <pep_file> [gtf_file]
```

## Output (written into `<job_dir>`)

- `iso_ids.npy` — isoform id per row, order fixed for every later stage
- `gene_names.npy` — only if a GTF was given
- `hmmscan_out.domtblout` — raw hmmscan output (kept for debugging)
- `domain_matrix.npy` — (N isoforms, 512 Pfam columns) binary presence matrix, fed to 04_analysis
