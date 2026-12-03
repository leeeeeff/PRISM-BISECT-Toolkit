#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_public_demo_from_upload.py
=================================
brain/heart ENCODE4 public long-read pilots (data/uploads/<job_id>/, produced end-to-end by
prism_app_flask/pipeline/run_upload_pipeline.py — same generic scripts as brain_672/muscle's own
precompute) into the same 4-file shape dataset_summary.py's TISSUES dict expects, so /mydata's
full dashboard (triage / GO distribution / novel-GO Venn / structural-type / module-landscape
coverage panels) renders for them exactly like the brain_672/muscle demos — not the simplified
upload-results table.

Only 4 files are actually required (dataset_summary.load_tissue): scores/ids/types/gene_ids.
DTU is optional and correctly None for a single bulk sample (no condition groups to compare —
'muscle' demo already has DTU=None too). types (known/nic/nnic) isn't computed by the upload
pipeline itself, but the isoform ids it produces preserve IsoQuant's suffix
(ENST... = known, transcriptNNN.chrX.nic / .nnic = novel) — verified 0 unclassifiable ids across
both pilots this session, so it's derived here by string parsing, not re-run through IsoQuant.

go term alignment: run_upload_pipeline.py's score_new_isoforms.py scores against the same
18-term production panel as 'muscle' — verified id set AND order identical to
prism_app.core.go_utils.TISSUE_PRESETS['muscle'] this session, which is what
dataset_summary._go_terms() falls back to for any tissue key not prefixed "brain".

실행: conda activate isoform_env; python prism_app_flask/precompute/build_public_demo_from_upload.py
"""
from pathlib import Path

import numpy as np

ROOT = Path('/home/welcome1/sw1686/DIFFUSE')
UPLOADS = ROOT / 'prism_app_flask/data/uploads'
DEMO_DIR = ROOT / 'prism_app/data/demo'

JOBS = {
    'encode4_brain': '015c66fe-4659-4133-b5e8-545c55824b3b',
    'encode4_heart': '3fe49431-a208-4f59-819b-13e362bc2461',
}


def classify_type(iso_id: str) -> str:
    if iso_id.startswith('ENST'):
        return 'known'
    if iso_id.endswith('.nic'):
        return 'nic'
    if iso_id.endswith('.nnic'):
        return 'nnic'
    raise ValueError(f'unclassifiable isoform id: {iso_id!r}')


def main():
    for key, job_id in JOBS.items():
        job_dir = UPLOADS / job_id
        iso_ids = np.load(job_dir / 'iso_ids.npy', allow_pickle=True)
        gene_names = np.load(job_dir / 'gene_names.npy', allow_pickle=True)
        scores = np.load(job_dir / 'score_matrix.npy')
        assert len(iso_ids) == len(gene_names) == scores.shape[0], \
            f'{key}: row-count mismatch iso={len(iso_ids)} genes={len(gene_names)} scores={scores.shape[0]}'

        types = np.array([classify_type(str(i)) for i in iso_ids], dtype='<U5')

        np.save(DEMO_DIR / f'{key}_scores.npy', scores.astype(np.float32))
        np.save(DEMO_DIR / f'{key}_ids.npy', iso_ids)
        np.save(DEMO_DIR / f'{key}_types.npy', types)
        np.save(DEMO_DIR / f'{key}_gene_ids.npy', gene_names)

        vals, counts = np.unique(types, return_counts=True)
        breakdown = dict(zip(vals.tolist(), counts.tolist()))
        print(f'[{key}] {len(iso_ids)} isoforms, {len(set(gene_names.tolist()))} genes, '
              f'scores={scores.shape}, types={breakdown}')


if __name__ == '__main__':
    main()
