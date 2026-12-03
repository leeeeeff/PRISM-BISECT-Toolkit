#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
compute_alt_splicing_summary_generic.py
=========================================
Per-dataset alternative-splicing summary for an arbitrary isoform population (demo tissue or
user upload) — the generic-toolkit counterpart of the muscle/brain-specific research scripts
that originally produced the static Analysis Hub findings:
  - splice-event size / microexon: same difflib-diff logic as exp_brain_microexon_protein.py /
    exp_splice_size_brain_vs_muscle.py, generalized from within-gene 2-isoform pairs to
    canonical-anchored pairs (canonical + each non-canonical isoform per gene) so it also works
    for genes with >2 isoforms.
  - domain-direction + severity: domain_delta.npy (isoform - canonical, already produced by the
    upload pipeline when a GTF is given) + a FIXED pretrained severity direction (see
    hMuscle/model/build_severity_direction_pretrained.py — NOT a per-dataset refit, which would be
    statistically fragile for small uploads; this is a zero-shot projection, same spirit as
    score_new_isoforms.py's zero-shot GO scoring).

Explicitly NOT included: the "dilution law" (‖pooled‖/‖editcore‖) finding needs per-residue ESM-2
embeddings, which this pipeline only stores pooled (per-layer). That finding stays static/
Tutorial-only — see reports/layer_probe / model_interpretability_map sources for the original.

Requires (at minimum): --pep, --iso-ids, --gene-ids, --canonical-ref. Domain-direction and
severity are computed only if --domain-delta / --layer15 / --layer30 are also given (all
optional) — genes with too few resolved pairs to say anything are reported with null bins rather
than a misleadingly precise number.

실행:
  python compute_alt_splicing_summary_generic.py --pep input.pep --iso-ids iso_ids.npy \
    --gene-ids gene_names.npy --canonical-ref canonical_reference.tsv \
    [--domain-delta domain_delta.npy] [--layer15 esm2_layers/esm2_layer_15_t30_150M.npy] \
    [--layer30 esm2_layers/esm2_layer_30_t30_150M.npy] \
    [--severity-direction reports/severity_pairs/severity_direction_pretrained_L15L30.npy] \
    --out alt_splicing_summary.json
"""
import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'model'))
from build_severity_pairs import changed_intervals, parse_pep_sequences  # noqa: E402  (reused, not duplicated)
from build_domain_delta_generic import load_canonical_reference_4col  # noqa: E402  (reused, not duplicated)

MIN_BIN_N = 20  # below this, report raw aligned/decoupled rate only — no size-matched bins (would be noise)
N_BINS = 5


def load_ids(path):
    arr = np.load(path, allow_pickle=True)
    return [x.decode() if isinstance(x, bytes) else str(x) for x in arr]


def is_microexon(ops):
    """Same per-opcode classification as exp_brain_microexon_protein.py's indel_profile():
    1-9aa insert/delete blocks, or balanced 1-9aa replace blocks."""
    for tag, i1, i2, j1, j2 in ops:
        if tag == 'equal':
            continue
        la, lb = i2 - i1, j2 - j1
        if tag in ('insert', 'delete'):
            sz = lb if tag == 'insert' else la
            if 1 <= sz <= 9:
                return True
        elif tag == 'replace' and 1 <= max(la, lb) <= 9 and abs(la - lb) <= 9:
            return True
    return False


def _wilson_ci(count, n, z=1.96):
    """Wilson score interval — same treatment as the static Analysis Hub microexon panel's
    honesty-about-small-N fix (a per-dataset upload can have very few pairs)."""
    if n == 0:
        return None
    phat = count / n
    denom = 1 + z * z / n
    center = (phat + z * z / (2 * n)) / denom
    margin = z * np.sqrt(phat * (1 - phat) / n + z * z / (4 * n * n)) / denom
    return [round(float(center - margin), 4), round(float(center + margin), 4)]


def summarize_group(mask, splice_frac, domain_changed):
    if mask.sum() == 0:
        return {'n': 0}
    n = int(mask.sum())
    dcp = round(float(domain_changed[mask].mean()), 4) if domain_changed is not None else None
    dc_ci = _wilson_ci(int(domain_changed[mask].sum()), n) if domain_changed is not None else None
    return {
        'n': n,
        'mean_splice_fraction': round(float(splice_frac[mask].mean()), 4),
        'median_splice_fraction': round(float(np.median(splice_frac[mask])), 4),
        'frac_domain_changed': dcp,
        'frac_domain_changed_ci': dc_ci,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pep', required=True)
    ap.add_argument('--iso-ids', required=True)
    ap.add_argument('--gene-ids', required=True)
    ap.add_argument('--canonical-ref', required=True)
    ap.add_argument('--domain-delta', default=None)
    ap.add_argument('--layer15', default=None)
    ap.add_argument('--layer30', default=None)
    ap.add_argument('--severity-direction', default=None)
    ap.add_argument('--out', required=True)
    args = ap.parse_args()

    iso_ids = load_ids(args.iso_ids)
    gene_ids = load_ids(args.gene_ids)
    seqs = parse_pep_sequences(args.pep)
    gene_to_canonical_raw = load_canonical_reference_4col(args.canonical_ref)
    gene_to_canonical = {g: v[0] for g, v in gene_to_canonical_raw.items()}

    domain_delta = np.load(args.domain_delta) if args.domain_delta else None
    have_severity = args.layer15 and args.layer30 and args.severity_direction
    if have_severity:
        pooled = np.concatenate([np.load(args.layer15).astype(np.float32),
                                  np.load(args.layer30).astype(np.float32)], axis=1)
        direction = np.load(args.severity_direction).astype(np.float32)
    else:
        pooled = direction = None

    gene_to_isoidx = defaultdict(list)
    for i, g in enumerate(gene_ids):
        gene_to_isoidx[g].append(i)

    splice_frac, edit_size, microexon_flag, domain_changed_bin, domain_diff_count, severity_score = \
        [], [], [], [], [], []
    n_genes_multi = n_no_canonical = n_missing_seq = 0

    for gene, idxs in gene_to_isoidx.items():
        if len(idxs) < 2:
            continue
        can_idx = gene_to_canonical.get(gene)
        if can_idx is None or can_idx not in idxs:
            n_no_canonical += 1
            continue
        n_genes_multi += 1
        can_id = iso_ids[can_idx]
        if can_id not in seqs:
            n_missing_seq += 1
            continue

        for other_idx in idxs:
            if other_idx == can_idx:
                continue
            other_id = iso_ids[other_idx]
            if other_id not in seqs:
                n_missing_seq += 1
                continue

            seq_can, seq_other = seqs[can_id], seqs[other_id]
            if seq_can == seq_other:
                continue

            if len(seq_can) >= len(seq_other):
                long_idx, short_idx, long_s, short_s, canonical_is_lo = can_idx, other_idx, seq_can, seq_other, False
            else:
                long_idx, short_idx, long_s, short_s, canonical_is_lo = other_idx, can_idx, seq_other, seq_can, True

            ivs, size, ops = changed_intervals(long_s, short_s)
            if size == 0 or not ivs:
                continue

            splice_frac.append(size / len(long_s))
            edit_size.append(size)  # changed-residue count, used below for size-quintile binning
            microexon_flag.append(is_microexon(ops))

            if domain_delta is not None:
                raw = float(domain_delta[other_idx].sum())
                signed = raw if canonical_is_lo else -raw  # convert "other - canonical" to long-short convention
                domain_diff_count.append(signed)
                domain_changed_bin.append(abs(raw) > 0)
            else:
                domain_diff_count.append(None)
                domain_changed_bin.append(None)

            if have_severity:
                D = pooled[long_idx] - pooled[short_idx]
                severity_score.append(float(D @ direction))
            else:
                severity_score.append(None)

    splice_frac = np.array(splice_frac)
    microexon_flag = np.array(microexon_flag, dtype=bool)
    domain_changed_arr = (np.array([x for x in domain_changed_bin], dtype=object) if domain_delta is not None else None)
    domain_changed_bool = domain_changed_arr.astype(bool) if domain_changed_arr is not None else None

    out = {
        'n_genes_multi_isoform_resolved': n_genes_multi,
        'n_pairs': int(len(splice_frac)),
        'n_skipped_no_canonical': n_no_canonical,
        'n_skipped_missing_seq': n_missing_seq,
        'splice_fraction_values': splice_frac.tolist(),
        'splice_fraction_summary': {
            'n': int(len(splice_frac)),
            'median': round(float(np.median(splice_frac)), 4) if len(splice_frac) else None,
            'mean': round(float(np.mean(splice_frac)), 4) if len(splice_frac) else None,
        },
        'microexon': {
            'all_microexon': summarize_group(microexon_flag, splice_frac, domain_changed_bool),
            'all_nonmicro': summarize_group(~microexon_flag, splice_frac, domain_changed_bool),
        },
        'domain_direction': None,
    }

    if domain_delta is not None:
        dcount = np.array([x if x is not None else np.nan for x in domain_diff_count])
        sizes = np.array(edit_size, dtype=np.float64)
        sev = np.array([x if x is not None else np.nan for x in severity_score]) if have_severity else None
        aligned = dcount > 0
        decoupled = dcount < 0
        dd = {
            'aligned_n': int(aligned.sum()),
            'decoupled_n': int(decoupled.sum()),
        }
        if not have_severity:
            dd['aligned_rate'] = dd['decoupled_rate'] = None
            dd['bins'] = None
            dd['bins_note'] = 'no severity direction/embeddings provided'
        else:
            dd['aligned_rate'] = round(float(np.mean(sev[aligned] > 0)), 4) if aligned.sum() else None
            dd['decoupled_rate'] = round(float(np.mean(sev[decoupled] > 0)), 4) if decoupled.sum() else None
            if aligned.sum() < MIN_BIN_N or decoupled.sum() < MIN_BIN_N:
                dd['bins'] = None
                dd['bins_note'] = (f'insufficient pairs for size-matched binning '
                                    f'(need >={MIN_BIN_N} each of aligned/decoupled, '
                                    f'have {int(aligned.sum())}/{int(decoupled.sum())})')
            else:
                # same quintile-binning scheme as domain_direction_size_matched.py: bin edges from
                # the decoupled subset's edit-size distribution, applied to both subsets.
                quantiles = np.linspace(0, 1, N_BINS + 1)
                bin_edges = np.quantile(sizes[decoupled], quantiles)
                bin_edges[0], bin_edges[-1] = -np.inf, np.inf
                dec_bin = np.digitize(sizes[decoupled], bin_edges[1:-1])
                ali_bin = np.digitize(sizes[aligned], bin_edges[1:-1])
                sev_dec, sev_ali = sev[decoupled], sev[aligned]
                bins = []
                for k in range(N_BINS):
                    dm, am = dec_bin == k, ali_bin == k
                    bins.append({
                        'bin': k,
                        'decoupled_n': int(dm.sum()),
                        'decoupled_rate': round(float(np.mean(sev_dec[dm] > 0)), 4) if dm.sum() else None,
                        'aligned_n': int(am.sum()),
                        'aligned_rate': round(float(np.mean(sev_ali[am] > 0)), 4) if am.sum() else None,
                    })
                dd['bins'] = bins
                dd['bins_note'] = None
        out['domain_direction'] = dd

    Path(args.out).write_text(json.dumps(out, indent=2))
    print(f"[Save] {args.out}")
    print(f"  genes_multi_resolved={n_genes_multi}  pairs={len(splice_frac)}  "
          f"microexon={int(microexon_flag.sum())}/{len(microexon_flag)}")
    if domain_delta is not None:
        print(f"  domain_direction: aligned={out['domain_direction']['aligned_n']} "
              f"decoupled={out['domain_direction']['decoupled_n']}")


if __name__ == '__main__':
    main()
