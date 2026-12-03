# -*- coding: utf-8 -*-
"""
compute_sequence_covariates_generic.py
=======================================
Argparse-parameterized sequence covariates for an arbitrary protein FASTA, reusing the exact
scales/functions from prism_app_flask/precompute/build_brain_covariates.py (disorder_frac,
helix/sheet_nterm, hydro_nterm) AND build_brain_domains.py's later E1 extension (charge_nterm,
aromatic_nterm) — both imported, not duplicated. The deployed brain covariates.npz is the union of
these two scripts' output (the second appends 2 columns to the first's file); this script produces
all 6 columns in one pass so a new dataset gets full parity in one run.

Simplification vs. the brain version: brain's scripts need a GTF↔ENST↔pep crosswalk because its
672-id array (transcript_name convention, e.g. "A1BG-204") doesn't match its TransDecoder pep
headers (ENST convention) directly. A generic upload's protein FASTA is already keyed by the
uploader's own isoform id (same convention as compute_esm2_embeddings.py expects) — so this script
reads --pep directly, no crosswalk needed.

실행:
  python compute_sequence_covariates_generic.py --pep <protein FASTA> --out covariates.npz
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'prism_app_flask' / 'precompute'))
from build_brain_covariates import KD, PA, PB, mean_scale, pct_rank  # noqa: E402
from build_brain_domains import AROM, CHARGE  # noqa: E402

NTERM = 60


def parse_pep(pep_path):
    """FASTA -> {iso_id (header token up to first whitespace, .p# suffix stripped): protein seq}."""
    seqs = {}
    cur, buf = None, []

    def flush():
        if cur and buf:
            s = ''.join(buf).replace('*', '')
            if cur not in seqs or len(s) > len(seqs[cur]):
                seqs[cur] = s

    import re
    with open(pep_path) as f:
        for line in f:
            if line.startswith('>'):
                flush()
                buf = []
                raw_id = line[1:].split()[0]
                cur = re.sub(r'\.p\d+$', '', raw_id)
            else:
                buf.append(line.strip())
    flush()
    return seqs


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pep', required=True, help='protein FASTA, headers = isoform ids')
    ap.add_argument('--iso-ids', required=True, help='.npy array giving row order for the output')
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    import metapredict as meta

    iso_ids = np.load(args.iso_ids, allow_pickle=True)
    iso_ids = [s.decode() if isinstance(s, bytes) else str(s) for s in iso_ids]
    N = len(iso_ids)

    print('[1/3] parsing pep...')
    seqs = parse_pep(args.pep)
    print(f'  {len(seqs)} sequences parsed')

    print('[2/3] computing covariates (metapredict + composition)...')
    vals = np.full((N, 6), np.nan, np.float32)  # disorder, helix, sheet, hydro, charge, aromatic
    covered = 0
    for i, iso_id in enumerate(iso_ids):
        seq = seqs.get(iso_id)
        if not seq:
            continue
        nt = seq[:NTERM]
        try:
            dis = meta.predict_disorder(seq)
            disfrac = float(np.mean(np.asarray(dis) > 0.5))
        except Exception:
            disfrac = np.nan
        charge = sum(CHARGE.get(a, 0) for a in nt) / len(nt) if nt else np.nan
        arom = sum(1 for a in nt if a in AROM) / len(nt) if nt else np.nan
        vals[i] = [disfrac, mean_scale(nt, PA), mean_scale(nt, PB), mean_scale(nt, KD), charge, arom]
        covered += 1
        if covered % 3000 == 0:
            print(f'    {covered} computed (at idx {i})...')

    print('[3/3] percentiles + save...')
    names = ['disorder_frac', 'helix_nterm', 'sheet_nterm', 'hydro_nterm', 'charge_nterm', 'aromatic_nterm']
    pct = np.stack([pct_rank(vals[:, j]) for j in range(len(names))], axis=1).astype(np.float32)
    mask = ~np.isnan(vals[:, 0])
    np.savez(args.out, values=vals, pct=pct, mask=mask, names=np.array(names))
    print(f'done. covered {covered}/{N} ({100*covered/N:.1f}%) -> {args.out}')


if __name__ == '__main__':
    main()
