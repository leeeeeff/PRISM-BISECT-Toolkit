#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
compute_dtu_generic.py
=======================
최소 기능 DTU(differential transcript usage): 조건(condition)별 quant 파일 N개(N>=2) ->
유전자별 isoform 사용비율(usage fraction)이 조건 간 통계적으로 다른가(chi-square, one-vs-rest).

기존 BISECT DTU(prism_app_flask/precompute/build_bisect_dtu.py)는 이미 계산된 chi-square 결과
(dhkim1674 개인 파이프라인 산출물)를 그냥 읽기만 하고, 그 chi-square 자체를 계산하는 generic한
코드는 이 레포에 없었다 — 이 스크립트가 그 계산 자체를 구현한다(방법론은 동일: gene-level
chi-square, isoform x condition contingency table).

출력 스키마는 prism_app/core/classifier.py::classify_isoforms 의 dtu_df 기대 컬럼
(isoform_id, pvalue, delta_IF 우선) + 기존 brain_dtu.tsv 실측 구조(각 isoform이 조건마다
한 row, pvalue는 그 유전자의 그 조건 vs 나머지 검정 결과가 반복됨)와 동일하게 맞춘다 —
dataset_summary.py 가 바로 소비할 수 있게.

통계: 유전자 g, 조건 c에 대해 "c vs 나머지 조건 합산"의 (isoform x {c, rest}) 2열 contingency
table 에 chi-square 독립성 검정(scipy.stats.chi2_contingency). isoform 2개 미만인 유전자,
총 count가 --min-total-count 미만인 유전자는 스킵(검정력 부족, degenerate table 방지).
padj 는 gene-level p-value 전체에 대해 Benjamini-Hochberg(BH)로 계산(참고용 — classifier.py는
'pvalue' 컬럼을 우선 사용, padj는 필수 아님).

입력 quant 파일 포맷: 2-컬럼 TSV(헤더 있어도/없어도 무관, 첫 컬럼=transcript id, 둘째=count 또는
TPM) — IsoQuant/Bambu/kallisto/salmon 등 어느 quantifier든 이 2열만 뽑으면 됨(quantifier
자체는 안 가림).

입력:
  --condition LABEL=PATH   (2회 이상 반복, 조건마다 1개)
  --iso-ids job_dir/iso_ids.npy
  --gene-ids job_dir/gene_names.npy   (parse_input_generic.py --gtf 로 생성된 것, 필수)
  --out job_dir/dtu.tsv
  --min-total-count (기본 10) 유전자당 전 조건 합산 count 최소치

실행:
  python compute_dtu_generic.py --condition control=ctrl.tsv --condition disease=dis.tsv \
    --iso-ids job_dir/iso_ids.npy --gene-ids job_dir/gene_names.npy --out job_dir/dtu.tsv
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import chi2_contingency


def load_ids(p):
    arr = np.load(p, allow_pickle=True)
    return [x.decode() if isinstance(x, bytes) else str(x) for x in arr]


def load_quant(path):
    """2열 TSV(transcript_id, value) -> dict. 헤더/주석(#) 줄은 값 파싱 실패 시 건너뜀."""
    out = {}
    with open(path) as f:
        for line in f:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 2:
                continue
            try:
                out[parts[0]] = float(parts[1])
            except ValueError:
                continue  # header row
    return out


def bh_adjust(pvals):
    """Benjamini-Hochberg — 참고용 padj 컬럼(외부 의존성 없이 직접 구현)."""
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = pvals[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--condition', action='append', required=True,
                     help='LABEL=PATH, repeat >=2 times (one per condition)')
    ap.add_argument('--iso-ids', required=True)
    ap.add_argument('--gene-ids', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--min-total-count', type=float, default=10.0)
    args = ap.parse_args()

    conditions = []
    for spec in args.condition:
        if '=' not in spec:
            raise SystemExit(f'--condition must be LABEL=PATH, got {spec!r}')
        label, path = spec.split('=', 1)
        conditions.append((label, Path(path)))
    if len(conditions) < 2:
        raise SystemExit(f'need >=2 --condition entries for DTU, got {len(conditions)}')

    iso_ids = load_ids(args.iso_ids)
    gene_ids = load_ids(args.gene_ids)
    assert len(iso_ids) == len(gene_ids), \
        f'iso_ids ({len(iso_ids)}) and gene_ids ({len(gene_ids)}) length mismatch'
    n_iso = len(iso_ids)
    n_cond = len(conditions)

    print(f'Loading {n_cond} condition quant files...')
    mat = np.zeros((n_iso, n_cond), dtype=np.float64)
    for c, (label, path) in enumerate(conditions):
        q = load_quant(path)
        matched = 0
        for i, iso_id in enumerate(iso_ids):
            v = q.get(iso_id)
            if v is not None:
                mat[i, c] = v
                matched += 1
        print(f'  [{label}] {path.name}: {matched}/{n_iso} isoforms matched, '
              f'{len(q)} rows in file')

    gene_to_rows = defaultdict(list)
    for i, g in enumerate(gene_ids):
        gene_to_rows[g].append(i)

    rows_out = []
    n_genes_tested = n_genes_skipped_single_iso = n_genes_skipped_low_count = 0
    gene_pvals_by_condition = defaultdict(list)  # (gene, condition_idx) order for BH per condition

    for gene, rows in gene_to_rows.items():
        if len(rows) < 2:
            n_genes_skipped_single_iso += 1
            continue
        rows_arr = np.asarray(rows)
        sub = mat[rows_arr]  # (n_iso_of_gene, n_cond)
        if sub.sum() < args.min_total_count:
            n_genes_skipped_low_count += 1
            continue
        n_genes_tested += 1

        for c, (label, _path) in enumerate(conditions):
            counts_c = sub[:, c]
            counts_rest = sub[:, [j for j in range(n_cond) if j != c]].sum(axis=1)
            if counts_c.sum() <= 0 or counts_rest.sum() <= 0:
                continue  # degenerate — this condition (or "rest") has zero signal for this gene
            table = np.column_stack([counts_c, counts_rest])
            try:
                _chi2, pval, _dof, _exp = chi2_contingency(table)
            except ValueError:
                continue  # e.g. a row/col entirely zero after all — skip rather than crash
            if_c = counts_c / counts_c.sum()
            if_rest = counts_rest / counts_rest.sum()
            delta_if = if_c - if_rest
            for k, r in enumerate(rows_arr):
                rows_out.append({'isoform_id': iso_ids[r], 'gene_id': gene,
                                  'delta_IF': round(float(delta_if[k]), 4),
                                  'pvalue': pval, 'condition': label})
            gene_pvals_by_condition[label].append(pval)

    # BH padj — separately per condition (each condition is its own family of gene-level tests)
    padj_lookup = {}
    for label, pvals in gene_pvals_by_condition.items():
        adj = bh_adjust(pvals)
        # re-walk in the same order genes were appended for this condition
        idx = 0
        for gene, rows in gene_to_rows.items():
            if len(rows) < 2:
                continue
            rows_arr = np.asarray(rows)
            sub = mat[rows_arr]
            if sub.sum() < args.min_total_count:
                continue
            c = [i for i, (lab, _) in enumerate(conditions) if lab == label][0]
            counts_c = sub[:, c]
            counts_rest = sub[:, [j for j in range(n_cond) if j != c]].sum(axis=1)
            if counts_c.sum() <= 0 or counts_rest.sum() <= 0:
                continue
            padj_lookup[(gene, label)] = adj[idx]
            idx += 1

    for row in rows_out:
        row['padj'] = round(float(padj_lookup.get((row['gene_id'], row['condition']), float('nan'))), 6)
        row['pvalue'] = round(float(row['pvalue']), 6)

    out_path = Path(args.out)
    with open(out_path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['isoform_id', 'gene_id', 'delta_IF', 'pvalue', 'padj', 'condition'],
                            delimiter='\t')
        w.writeheader()
        w.writerows(rows_out)

    n_sig = len({(r['gene_id'], r['condition']) for r in rows_out if r['pvalue'] < 0.05})
    print(f'\n[Done] genes tested: {n_genes_tested} (skipped: {n_genes_skipped_single_iso} single-isoform, '
          f'{n_genes_skipped_low_count} low-count<{args.min_total_count})')
    print(f'  {len(rows_out)} isoform-condition rows written, {n_sig} (gene,condition) pairs p<0.05')
    print(f'Saved: {out_path}')


if __name__ == '__main__':
    main()
