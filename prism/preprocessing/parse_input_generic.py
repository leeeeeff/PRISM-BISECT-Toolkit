#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
parse_input_generic.py
=======================
Step 0 of the PRISM+BISECT toolkit chain (prism-bisect-toolkit/01_hmmscan/) for an arbitrary
isoform population. Extracts the isoform id list from a protein FASTA's headers, and (if a GTF is
also given) the gene name each isoform belongs to — the same logic already proven in
prism_app_flask/pipeline/run_upload_pipeline.py's parse_pep_headers()/extract_gtf_gene_map()
(kept there unchanged; this is a standalone-callable twin for the toolkit path, not a refactor of
the live upload pipeline).

Matches whichever of transcript_name / transcript_id / version-stripped transcript_id the pep's own
ids actually use, since different upstream pipelines (IsoQuant vs a plain TransDecoder/ENST run)
key on either convention — guessing wrong silently drops every gene match.

실행:
  python parse_input_generic.py --pep input.pep [--gtf input.gtf[.gz]] --out-dir <job_dir>
"""
import argparse
import gzip
import re

import numpy as np


def parse_pep_headers(pep_path):
    """headers -> ORF-suffix-stripped isoform ids, de-duplicated, order-preserving."""
    ids = []
    with open(pep_path) as f:
        for line in f:
            if line.startswith('>'):
                raw = line[1:].split()[0]
                ids.append(re.sub(r'\.p\d+$', '', raw))
    seen, uniq = set(), []
    for i in ids:
        if i not in seen:
            seen.add(i)
            uniq.append(i)
    return uniq


def extract_gtf_gene_map(gtf_path, keep_ids):
    """gene_name (fallback gene_id) per transcript, restricted to keep_ids."""
    keep = set(keep_ids)
    gene_of = {}
    opener = gzip.open if str(gtf_path).endswith('.gz') else open
    with opener(gtf_path, 'rt') as f:
        for line in f:
            if '\ttranscript\t' not in line:
                continue
            mn = re.search(r'transcript_name "([^"]+)"', line)
            mi = re.search(r'transcript_id "([^"]+)"', line)
            candidates = []
            if mn:
                candidates.append(mn.group(1))
            if mi:
                candidates.append(mi.group(1))
                candidates.append(mi.group(1).split('.')[0])
            tid = next((c for c in candidates if c in keep), None)
            if tid is None:
                continue
            gn = re.search(r'gene_name "([^"]+)"', line)
            gi = re.search(r'gene_id "([^"]+)"', line)
            gene_of[tid] = (gn.group(1) if gn else None) or (gi.group(1) if gi else tid)
    return gene_of


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pep', required=True, help='protein FASTA (TransDecoder-style headers ok)')
    ap.add_argument('--gtf', default=None, help='optional GTF/.gtf.gz, for gene-name matching')
    ap.add_argument('--out-dir', required=True, help='writes iso_ids.npy [+ gene_names.npy]')
    args = ap.parse_args()

    iso_ids = parse_pep_headers(args.pep)
    np.save(f'{args.out_dir}/iso_ids.npy', np.array(iso_ids, dtype=object))
    print(f'[Save] {args.out_dir}/iso_ids.npy  n={len(iso_ids)}')

    if args.gtf:
        gene_of = extract_gtf_gene_map(args.gtf, iso_ids)
        gene_names = [gene_of.get(i, i) for i in iso_ids]
        np.save(f'{args.out_dir}/gene_names.npy', np.array(gene_names, dtype=object))
        print(f'[Save] {args.out_dir}/gene_names.npy  {len(gene_of)}/{len(iso_ids)} gene-matched from GTF')
    else:
        print('[Skip] no --gtf given, gene_names.npy not written (per-isoform mode only)')


if __name__ == '__main__':
    main()
