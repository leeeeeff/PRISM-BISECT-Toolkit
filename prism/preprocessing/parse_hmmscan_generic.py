# -*- coding: utf-8 -*-
"""
parse_hmmscan_generic.py
=========================
Argparse-parameterized hmmscan domtblout -> (N, 512) binary Pfam presence matrix for an arbitrary
isoform population.

Matches the BRAIN convention (this app's deployed universe, not the muscle-train convention), by
user decision (2026-07-30): reuses the FIXED v1 Pfam vocabulary
(results_isoform/features/domain_pfam_vocab.txt — NOT the v2/suffixed one used by
build_train_domain_from_hmmscan.py for muscle-train) and applies NO i-Evalue filter, mirroring
step2e_parse_hmmscan_to_domain_list.py's build of domain_matrix_brain_full.npy exactly, so a new
upload's domain_delta is directly comparable to the brain data this app already deploys.

Query-name handling: TransDecoder emits ORF-numbered headers (<id>.p1, occasionally .p2/.p3 for a
transcript with >1 candidate ORF). step2e's brain builder assumed exactly ".p1" per transcript; this
script instead strips any ".pN" suffix from domtblout query names and UNIONS hits across all ORF
numbers for the same base id — identical result when there is only one ORF (the common case, and
what step2e's data actually had), strictly more correct when there is more than one.

실행:
  python parse_hmmscan_generic.py --domtblout hmmscan_out.domtblout --iso-ids iso_ids.npy \
    --out domain_matrix.npy [--vocab domain_pfam_vocab.txt] [--ievalue 1e-5, default: no filter]
"""
import argparse
import re
from collections import defaultdict

import numpy as np

DEFAULT_VOCAB = '../results_isoform/features/domain_pfam_vocab.txt'

_ORF_SUFFIX_RE = re.compile(r'\.p\d+$')


def parse_domtblout(domtbl_path, ievalue_thresh):
    """ievalue_thresh=None -> no filtering (brain convention)."""
    nm_to_pfams = defaultdict(set)
    n_lines = 0
    with open(domtbl_path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.split()
            if len(parts) < 22:
                continue
            n_lines += 1
            pfam_acc = parts[1].split('.')[0]
            nm_id = _ORF_SUFFIX_RE.sub('', parts[3])
            if not pfam_acc.startswith('PF'):
                continue
            if ievalue_thresh is not None:
                ievalue = float(parts[12])
                if ievalue >= ievalue_thresh:
                    continue
            nm_to_pfams[nm_id].add(pfam_acc)
    print(f"  Parsed {n_lines} domain hits, {len(nm_to_pfams)} query ids (ORF-suffix stripped) with >=1 Pfam hit")
    return nm_to_pfams


def load_vocab(vocab_path):
    pfam_to_col = {}
    with open(vocab_path) as f:
        for line in f:
            col, pfam, freq = line.strip().split('\t')
            pfam_to_col[pfam] = int(col)
    return pfam_to_col


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--domtblout', required=True)
    ap.add_argument('--iso-ids', required=True, help='.npy array giving row order for the output matrix')
    ap.add_argument('--out', required=True)
    ap.add_argument('--vocab', default=DEFAULT_VOCAB, help='fixed Pfam column vocabulary (do not regenerate)')
    ap.add_argument('--ievalue', type=float, default=None, help='default: no filter (brain convention)')
    args = ap.parse_args()

    print("[1] Parsing hmmscan domtblout ...")
    nm_to_pfams = parse_domtblout(args.domtblout, args.ievalue)

    print("[2] Loading fixed Pfam vocabulary ...")
    pfam_to_col = load_vocab(args.vocab)
    n_pfam = len(pfam_to_col)
    print(f"  vocab size: {n_pfam}  ({args.vocab})")

    iso_ids = np.load(args.iso_ids, allow_pickle=True)
    iso_ids = [s.decode() if isinstance(s, bytes) else str(s) for s in iso_ids]
    N = len(iso_ids)

    print("[3] Building binary presence matrix ...")
    dm = np.zeros((N, n_pfam), dtype=np.float32)
    n_found = 0
    for i, iso in enumerate(iso_ids):
        pfams = nm_to_pfams.get(iso, set())
        if pfams:
            n_found += 1
        for p in pfams:
            if p in pfam_to_col:
                dm[i, pfam_to_col[p]] = 1.0

    nz = (dm != 0).any(axis=1).sum()
    all_pfams = set(p for s in nm_to_pfams.values() for p in s)
    overlap = all_pfams & set(pfam_to_col.keys())
    print(f"  Matrix: {dm.shape}, {nz}/{N} ({100*nz/N:.1f}%) with domains "
          f"(query ids matched by exact iso-id string: {n_found}/{N})")
    print(f"  Vocab overlap: {len(overlap)}/{n_pfam}")

    np.save(args.out, dm)
    print(f"[Save] {args.out} shape={dm.shape}")


if __name__ == '__main__':
    main()
