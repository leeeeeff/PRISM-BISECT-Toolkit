# -*- coding: utf-8 -*-
"""
build_domain_delta_generic.py
==============================
Argparse-parameterized domain_delta computation for an arbitrary isoform population, reusing the
exact math from build_domain_delta_v2.py's compute_domain_delta_v2() (imported, not duplicated):
  domain_delta[i] = domain_matrix[i] - domain_matrix[canonical_row_of_gene(i)]

NOTE on canonical-reference schema: build_domain_delta_v2.py's own load_canonical_reference() parses
the *muscle* 6-column canonical_reference.tsv (gene_versioned-keyed). The output of this project's
generic canonical builder (build_canonical_reference_generic.py, same schema as
canonical_reference_brain.tsv) is a *different*, 4-column schema (gene_name, canonical_iso_idx,
canonical_iso_id, canonical_source). This script's loader matches that 4-column schema so the two
generic scripts chain directly — it is intentionally not the same loader as the muscle pipeline.

--domain-matrix and --canonical-ref must be row-aligned to the SAME isoform ordering as --iso-ids/
--gene-ids (i.e. canonical_iso_idx in the reference file indexes rows of this domain_matrix).

실행:
  python build_domain_delta_generic.py --domain-matrix domain_matrix.npy \
    --canonical-ref canonical_reference.tsv --iso-ids iso_ids.npy --gene-ids gene_names.npy \
    --out domain_delta.npy
"""
import argparse

import numpy as np

from build_domain_delta_v2 import compute_domain_delta_v2


def load_canonical_reference_4col(ref_path):
    """canonical_reference_brain.tsv-style (gene_name, canonical_iso_idx, canonical_iso_id, canonical_source).
    Returns: {gene_name: (canonical_idx, canonical_iso_id, source)}"""
    print("[Ref] Loading {} ...".format(ref_path))
    gene_to_canonical = {}
    with open(ref_path) as f:
        f.readline()  # header
        for line in f:
            parts = line.rstrip('\n').split('\t')
            if len(parts) >= 4 and parts[1] != '':
                gene_name, can_idx, can_iso, source = parts[0], int(parts[1]), parts[2], parts[3]
                gene_to_canonical[gene_name] = (can_idx, can_iso, source)
    print("  Loaded {} gene -> canonical mappings".format(len(gene_to_canonical)))
    return gene_to_canonical


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--domain-matrix', required=True)
    ap.add_argument('--canonical-ref', required=True, help='4-column canonical_reference.tsv (see build_canonical_reference_generic.py)')
    ap.add_argument('--iso-ids', required=True)
    ap.add_argument('--gene-ids', required=True, help='gene symbols, row-aligned with --iso-ids/--domain-matrix')
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    iso_list = np.load(args.iso_ids, allow_pickle=True)
    iso_list = [s.decode() if isinstance(s, bytes) else str(s) for s in iso_list]

    gene_list = np.load(args.gene_ids, allow_pickle=True)
    gene_list = [g.decode() if isinstance(g, bytes) else str(g) for g in gene_list]

    domain_matrix = np.load(args.domain_matrix, allow_pickle=True)
    print("[Load] domain_matrix: {} dtype={}".format(domain_matrix.shape, domain_matrix.dtype))

    gene_to_canonical = load_canonical_reference_4col(args.canonical_ref)

    delta = compute_domain_delta_v2(iso_list, gene_list, gene_to_canonical, domain_matrix)

    np.save(args.out, delta)
    print("[Save] {} shape={}".format(args.out, delta.shape))
    print("\n[Done]")


if __name__ == '__main__':
    main()
