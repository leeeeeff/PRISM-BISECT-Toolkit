# -*- coding: utf-8 -*-
"""
build_canonical_reference_generic.py
=====================================
Argparse-parameterized version of build_canonical_reference_brain.py for use on
arbitrary (non-brain, non-muscle) isoform populations — e.g. a user's own upload.

Same 4-tier canonical priority (MANE_Select > Ensembl_canonical > appris_principal_1 >
longest protein sequence present), reusing the exact parsing/selection functions from
build_canonical_reference_brain.py (imported, not duplicated).

실행:
  python build_canonical_reference_generic.py \
    --gtf <GENCODE-or-matching GTF.gz> \
    --iso-ids <isoform_ids.npy> --gene-names <gene_names.npy> \
    --pep <protein FASTA> --out <canonical_reference.tsv>
"""
import argparse
import gzip
import shutil
import tempfile
from pathlib import Path

import numpy as np

from build_canonical_reference_brain import (
    determine_canonical,
    parse_gencode_canonical_by_name,
    parse_pep_lengths,
    save_results,
)


def _ensure_gzipped(gtf_path: str) -> str:
    """parse_gencode_canonical_by_name (build_canonical_reference_brain.py) hardcodes gzip.open —
    it was only ever run against .gtf.gz inputs. A generic upload may hand us plain-text .gtf, so
    transparently gzip a temp copy rather than touching the imported original."""
    if gtf_path.endswith('.gz'):
        return gtf_path
    tmp = tempfile.NamedTemporaryFile(suffix='.gtf.gz', delete=False)
    tmp.close()
    with open(gtf_path, 'rb') as src, gzip.open(tmp.name, 'wb') as dst:
        shutil.copyfileobj(src, dst)
    return tmp.name


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--gtf', required=True, help='GENCODE-format GTF(.gz or plain text), transcript_name-keyed')
    ap.add_argument('--iso-ids', required=True, help='.npy array of isoform ids (transcript_name convention)')
    ap.add_argument('--gene-names', required=True, help='.npy array of gene symbols, same order as --iso-ids')
    ap.add_argument('--pep', required=True, help='protein FASTA, headers matching --iso-ids (optionally .p# suffixed)')
    ap.add_argument('--out', required=True, help='output canonical_reference.tsv path')
    args = ap.parse_args()

    iso_ids = np.load(args.iso_ids, allow_pickle=True)
    iso_ids = [s.decode() if isinstance(s, bytes) else str(s) for s in iso_ids]

    gene_names = np.load(args.gene_names, allow_pickle=True)
    gene_names = [g.decode() if isinstance(g, bytes) else str(g) for g in gene_names]

    print("[Load] {} isoforms, {} genes ({} unique)".format(
        len(iso_ids), len(gene_names), len(set(gene_names))))

    gtf_gz = _ensure_gzipped(args.gtf)
    gene_mane, gene_ensembl, gene_appris = parse_gencode_canonical_by_name(gtf_gz)
    if gtf_gz != args.gtf:
        Path(gtf_gz).unlink(missing_ok=True)
    iso_len = parse_pep_lengths(args.pep)

    results = determine_canonical(iso_ids, gene_names, gene_mane, gene_ensembl, gene_appris, iso_len)
    save_results(results, args.out)

    print("\n[Done]")


if __name__ == '__main__':
    main()
