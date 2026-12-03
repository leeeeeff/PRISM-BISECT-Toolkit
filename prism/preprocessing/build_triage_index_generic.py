#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_triage_index_generic.py
==============================
canonical.json + domains.json for ANY job_dir that has a GTF (canonical_reference.tsv) and an
hmmscan run (hmmscan_out.domtblout) — the two files /mydata's triage-ranked-list panel
(prism_app_flask/data_layer/dataset_summary.py::_triage_rows_raw) needs to detect real
domain-family loss/gain/truncation per isoform vs its gene's canonical, instead of degrading to
novel-GO-only evidence.

Previously this logic only existed as prism_app_flask/precompute/build_brain_domains.py +
build_canonical_map.py, hardcoded to the brain_672 universe's own file layout (transcript_name
crosswalk, fixed paths under prism_app/data/demo/). This is the same computation generalized to
any job_dir's own iso_ids.npy — no crosswalk needed here because hmmscan/canonical_reference were
already run keyed directly by the job's own isoform ids (parse_input_generic.py's convention,
shared by both prism_app_flask/pipeline/run_upload_pipeline.py and
prism-bisect-toolkit/04_analysis/run.sh — same generic scripts, same job_dir layout).

domain-family merge rule and i-Evalue<=1e-3 cutoff are copied verbatim from
build_brain_domains.py so triage evidence is comparable across brain_672 and any generic job.

covariates.npz needs no separate step — compute_sequence_covariates_generic.py already writes
the {values,pct,mask,names} shape dataset_summary.py's brain_covariates() loader expects; just
point/copy the job_dir's own covariates.npz alongside these two outputs.

입력 (job_dir 안):
  iso_ids.npy               모든 파이프라인이 공유하는 isoform id 순서(row index 기준)
  canonical_reference.tsv   build_canonical_reference_generic.py 출력 (gene_name, canonical_iso_id,
                             canonical_source 컬럼)
  hmmscan_out.domtblout     01_hmmscan / run_upload_pipeline.py 의 hmmscan 원시 출력

출력 (--out-dir, 기본 job_dir 자체):
  canonical.json   { gene_name: {"id": canonical_iso_id, "row": <int>, "source": str} }
  domains.json     { isoform_id: [{"name","start","end","evalue"}, ...] }   (i-Evalue<=1e-3, merged)

실행:
  python build_triage_index_generic.py --job-dir <dir> [--out-dir <dir>]
"""
import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np


def load_ids(p):
    arr = np.load(p, allow_pickle=True)
    return [x.decode() if isinstance(x, bytes) else str(x) for x in arr]


def build_canonical(canonical_ref_path, iso_ids):
    id_to_row = {i: r for r, i in enumerate(iso_ids)}
    out = {}
    n_rows = n_present = n_no_ref = 0
    with open(canonical_ref_path) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            n_rows += 1
            gene = row['gene_name']
            cid = row['canonical_iso_id']
            src = row.get('canonical_source', '')
            if src == 'no_CDS' or not cid or cid == 'NA':
                n_no_ref += 1
                continue
            r = id_to_row.get(cid)
            if r is None:
                continue  # canonical isoform id not present in this job's own iso_ids (shouldn't
                          # happen — canonical_reference_generic.py picks from the same iso_ids —
                          # kept as a safety skip, not an error, matching build_canonical_map.py)
            out[gene] = {'id': cid, 'row': r, 'source': src}
            n_present += 1
    return out, n_rows, n_present, n_no_ref


def build_domains(domtblout_path, iso_id_set):
    """iso_id -> merged [{name,start,end,evalue}], i-Evalue<=1e-3. Same rule as
    build_brain_domains.py, minus the brain-only name->ENST crosswalk (not needed — domtblout
    query names here already ARE this job's own iso_ids, just with the TransDecoder .pN suffix)."""
    iso_dom = {}
    with open(domtblout_path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            p = line.split()
            if len(p) < 19:
                continue
            q = re.sub(r'\.p\d+$', '', p[3])
            if q not in iso_id_set:
                continue
            try:
                ie = float(p[12]); af = int(p[17]); at = int(p[18])
            except ValueError:
                continue
            if ie > 1e-3:
                continue
            iso_dom.setdefault(q, []).append({'name': p[0], 'start': af, 'end': at, 'evalue': ie})

    domains = {}
    for iso_id, ds in iso_dom.items():
        ds = sorted(ds, key=lambda d: d['start'])
        merged = []
        for d in ds:
            if merged and d['name'] == merged[-1]['name'] and d['start'] <= merged[-1]['end'] + 10:
                merged[-1]['end'] = max(merged[-1]['end'], d['end'])
                merged[-1]['evalue'] = min(merged[-1]['evalue'], d['evalue'])
            else:
                merged.append(dict(d))
        domains[iso_id] = [{'name': d['name'], 'start': d['start'], 'end': d['end'],
                             'evalue': float(f"{d['evalue']:.1e}")} for d in merged]
    return domains


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--job-dir', required=True)
    ap.add_argument('--out-dir', default=None, help='default: same as --job-dir')
    args = ap.parse_args()
    job_dir = Path(args.job_dir)
    out_dir = Path(args.out_dir) if args.out_dir else job_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    iso_ids = load_ids(job_dir / 'iso_ids.npy')
    iso_id_set = set(iso_ids)

    canon_ref = job_dir / 'canonical_reference.tsv'
    if canon_ref.exists():
        canonical, n_rows, n_present, n_no_ref = build_canonical(canon_ref, iso_ids)
        (out_dir / 'canonical.json').write_text(json.dumps(canonical))
        print(f'canonical.json: {n_rows} genes in reference, {n_no_ref} no_CDS/skip, '
              f'{n_present} written (canonical present in this job\'s own isoforms)')
    else:
        print(f'[skip] {canon_ref} not found (no GTF supplied for this job) — canonical.json not written')

    domtbl = job_dir / 'hmmscan_out.domtblout'
    if domtbl.exists():
        domains = build_domains(domtbl, iso_id_set)
        (out_dir / 'domains.json').write_text(json.dumps(domains))
        print(f'domains.json: {len(domains)}/{len(iso_ids)} isoforms '
              f'({100 * len(domains) / len(iso_ids):.1f}%) have >=1 domain hit')
    else:
        print(f'[skip] {domtbl} not found — domains.json not written')


if __name__ == '__main__':
    main()
