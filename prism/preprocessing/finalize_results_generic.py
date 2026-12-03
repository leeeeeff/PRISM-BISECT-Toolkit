#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
finalize_results_generic.py
============================
Last step of the PRISM+BISECT toolkit chain (prism-bisect-toolkit/04_analysis/). Assembles the
per-isoform outputs of the earlier stages into a single results.json, then zips the job directory's
key files into <job-dir>/<job-name>_results.zip — the file that gets fed into the Flask app's
"Upload your own data" (processed-data) tab.

Same assembly logic as prism_app_flask/pipeline/run_upload_pipeline.py's build_results_json()
(kept there unchanged for the live in-app pipeline; this is the standalone twin for the toolkit
path, plus the zip step that pipeline doesn't need since it serves results.json directly over
Flask).

입력 (모두 --job-dir 안에, 이전 단계들이 이미 만들어 둔 이름 그대로):
  iso_ids.npy                                 (parse_input_generic.py)
  gene_names.npy            (선택, GTF 있었을 때만)
  score_matrix.npy / score_matrix_meta.json   (03_prism/score_new_isoforms.py)
  Z_axis.npy                                  (04_analysis/apply_axis_projection.py)
  covariates.npz                              (04_analysis/compute_sequence_covariates_generic.py)
  domain_delta.npy          (선택, GTF 있었을 때만)

실행:
  python finalize_results_generic.py --job-dir <dir> [--job-name my_run]
"""
import argparse
import json
import zipfile
from pathlib import Path

import numpy as np

MANIFEST = ['iso_ids.npy', 'gene_names.npy', 'score_matrix.npy', 'score_matrix_meta.json',
            'Z_axis.npy', 'covariates.npz', 'domain_delta.npy', 'canonical.json', 'domains.json',
            'results.json']


def build_results_json(job_dir: Path, has_gtf: bool):
    iso_ids = np.load(job_dir / 'iso_ids.npy', allow_pickle=True)
    iso_ids = [s.decode() if isinstance(s, bytes) else str(s) for s in iso_ids]
    gene_names = None
    if has_gtf and (job_dir / 'gene_names.npy').exists():
        gn = np.load(job_dir / 'gene_names.npy', allow_pickle=True)
        gene_names = [s.decode() if isinstance(s, bytes) else str(s) for s in gn]

    scores = np.load(job_dir / 'score_matrix.npy')
    with open(job_dir / 'score_matrix_meta.json') as f:
        meta = json.load(f)
    go_terms = meta['go_terms']
    go_keys = list(go_terms.keys())

    Z = np.load(job_dir / 'Z_axis.npy')  # (N, 30, 8)
    axis_pos = Z.mean(axis=1)  # (N, 8)

    cov = np.load(job_dir / 'covariates.npz')
    cov_vals, cov_names = cov['values'], list(cov['names'])

    domain_delta = None
    if has_gtf and (job_dir / 'domain_delta.npy').exists():
        domain_delta = np.load(job_dir / 'domain_delta.npy')

    rows = []
    for i, iso_id in enumerate(iso_ids):
        s = scores[i]
        order = list(np.argsort(-s)[:3])
        row = {
            'isoform_id': iso_id,
            'gene': gene_names[i] if gene_names else None,
            'top_go': [{'go': go_keys[j], 'name': go_terms[go_keys[j]], 'score': round(float(s[j]), 4)}
                       for j in order],
            'all_go_scores': {go_keys[j]: round(float(s[j]), 4) for j in range(len(go_keys))},
            'axis_position': [round(float(x), 3) for x in axis_pos[i]],
            'covariates': {cov_names[j]: (None if np.isnan(cov_vals[i, j]) else round(float(cov_vals[i, j]), 4))
                           for j in range(len(cov_names))},
        }
        if domain_delta is not None:
            d = domain_delta[i]
            row['domain_delta_nonzero'] = bool(np.any(d != 0))
            row['domain_delta_n_changed'] = int(np.abs(d).sum())
        rows.append(row)

    out = {'go_terms': go_terms, 'isoforms': rows}
    (job_dir / 'results.json').write_text(json.dumps(out, indent=2))
    return len(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--job-dir', required=True)
    ap.add_argument('--job-name', default=None, help='zip filename stem (default: job-dir\'s own name)')
    args = ap.parse_args()

    job_dir = Path(args.job_dir).resolve()
    has_gtf = (job_dir / 'domain_delta.npy').exists() or (job_dir / 'gene_names.npy').exists()

    n = build_results_json(job_dir, has_gtf)
    print(f'[results.json] {n} isoforms')

    job_name = args.job_name or job_dir.name
    zip_path = job_dir / f'{job_name}_results.zip'
    with zipfile.ZipFile(zip_path, 'w', zipfile.ZIP_DEFLATED) as zf:
        for fname in MANIFEST:
            p = job_dir / fname
            if p.exists():
                zf.write(p, arcname=fname)
    print(f'[Save] {zip_path}  ({zip_path.stat().st_size / 1e6:.1f} MB) — upload this to the app')


if __name__ == '__main__':
    main()
