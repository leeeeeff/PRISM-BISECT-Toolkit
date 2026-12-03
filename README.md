# PRISM + BISECT

**PRISM** (Protein-isoform Resolution via Intrinsic Sequence Modeling) predicts Gene Ontology
terms for individual transcript isoforms from ESM-2 protein language model embeddings.
**BISECT** (Biological Isoform-Switch Evidence Characterization Tool) takes the isoforms PRISM
scores and assembles evidence for condition-associated isoform switches.

This repository is the **released** part of the project: the pipeline you can run on your own
data, the web application that reads its output, and the bring-your-own-data toolkit. The
research working repository — experiment scripts, intermediate results, manuscript drafts — is
kept separately.

> **What this is and is not.** PRISM is an instrument for measuring how far protein language
> model representations resolve isoform-level function, not a finished function predictor. Its
> own evaluation shows where it stops: see [IsoBench-R](https://github.com/leeeeeff/isobench-r),
> the audit framework built to measure exactly that.

---

## Repository layout

| Path | Contents |
|---|---|
| `toolkit/` | Four-stage bring-your-own-data pipeline (`01_hmmscan` → `04_analysis`) |
| `prism/preprocessing/` | The scripts the toolkit calls — input parsing, hmmscan parsing, ESM-2 embedding, PRISM scoring, axis projection, DTU |
| `app/` | Flask web application (blueprints, data layer, templates, deployment configuration) |
| `Dockerfile` | Container image for the pipeline environment |

## Pipeline

```
protein FASTA (+ optional GTF)
  └─ 01_hmmscan   Pfam-A domain annotation  → domain_matrix.npy
  └─ 02_esm2      ESM-2 embeddings, all layers
  └─ 03_prism     GO scoring head           → isoform × GO score matrix
  └─ 04_analysis  axis projection, sequence covariates, domain delta, canonical reference
                                            → <job>_results.zip
```

The zip uploads to the web application, which does parsing and visualisation only — all heavy
compute (hmmscan, ESM-2 forward passes, PRISM scoring) runs on your own machine.

## Quick start

```bash
conda env create -f toolkit/environment.yml
conda activate prism-bisect-toolkit

JOB=toolkit/result/my_run_001
mkdir -p "$JOB"

toolkit/01_hmmscan/run.sh   "$JOB" my_data.pep [my_data.gtf]
toolkit/02_esm2/run.sh      "$JOB" my_data.pep [gpu_id]
toolkit/03_prism/run.sh     "$JOB" [gpu_id]
toolkit/04_analysis/run.sh  "$JOB" my_data.pep [my_data.gtf] [job_name]
```

**Required once:** `Pfam-A.hmm` (~1.6 GB) from the InterPro/Pfam FTP, placed at
`prism/data/pfam/Pfam-A.hmm`. See `toolkit/01_hmmscan/README.md`.

**Inputs.** A protein FASTA is required; TransDecoder-style headers (`>MyTx1.p1`) and plain
`>MyTx1` both work. A GTF is optional — supplying one adds gene-name matching, a canonical
isoform reference, and domain gain/loss relative to each gene's canonical isoform.

## Web application

```bash
pip install -r app/requirements.txt
./app/run.sh dev      # http://localhost:8600
./app/run.sh prod     # gunicorn, 2 workers
```

`app/deploy/` holds a systemd unit and an nginx reverse-proxy configuration for running it as a
persistent service. Both are templates: replace the domain and paths before use.

The application ships its isoform index files but **not** the precomputed embedding matrices for
the brain and muscle datasets, which are too large for version control. Without them the
bundled datasets will not load; the upload path (`/mydata`), which reads a results zip produced
by the toolkit, works on its own.

## Status

Manuscript in preparation. Numbers quoted in this repository come from the project's own
evaluation and have not been through peer review.

## Licence

MIT. See `LICENSE`.
