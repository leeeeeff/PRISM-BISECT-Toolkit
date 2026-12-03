"""4개 alternative-splicing edit-size 발견 + GO stage-2 검증 결과 — Analysis Hub 시각화용 데이터 레이어.

각 함수는 과거 세션의 독립적 탐색 스크립트 산출물을 그대로 읽는다(재계산 아님, 로직도 안 바꿈):
  dilution_law()               <- b1d_dilution_curve.tsv / b1e_real_slim_dilution.tsv
  splice_size_by_tissue()      <- splice_size_brain_vs_muscle.json (이번 세션에 per-pair 배열 추가)
  microexon_summary()          <- microexon_protein.json (이번 세션에 per-pair 배열 추가)
  domain_direction_size_matched() <- severity_pairs 두 tsv, domain_direction_size_matched.py의
                                      비닝/부트스트랩 로직을 그대로 import(포크 아님)
  go_stage2_verification()     <- stage2_go_verify_results.json (v_stage2_go_verify.py 산출물).
                                      **캐시 안 함** — 백그라운드 실행 중 파일이 계속 갱신되므로
                                      요청마다 재읽기(다른 3개 finding과 달리 완결된 산출물이 아님).
"""
from __future__ import annotations

import sys
from functools import lru_cache

import numpy as np
import pandas as pd

from prism_app_flask import config

REPORTS = config.ROOT / 'reports'
VARSTRUCT = REPORTS / 'truebrain_rerun_20260714' / 'exp_variance_structure'
INTERP_MAP = REPORTS / 'model_interpretability_map'
SEVERITY_PAIRS = REPORTS / 'severity_pairs'
LAYER_PROBE = REPORTS / 'layer_probe'

_MODEL_DIR = str(config.ROOT / 'hMuscle' / 'model')
if _MODEL_DIR not in sys.path:
    sys.path.insert(0, _MODEL_DIR)


@lru_cache(maxsize=1)
def dilution_law() -> dict:
    """domain vs SLiM(짧은 모티프) edit 크기(insert_frac) vs pooling 생존율(ratio) — synthetic 515쌍
    + 실제 SLiM 773쌍. 두 적합 곡선(memory에 이미 기록된 계수)도 함께 반환, 재적합 안 함."""
    synth_p, real_p = INTERP_MAP / 'b1d_dilution_curve.tsv', INTERP_MAP / 'b1e_real_slim_dilution.tsv'
    if not (synth_p.exists() and real_p.exists()):
        return {'error': 'dilution law source files missing'}
    synth = pd.read_csv(synth_p, sep='\t')
    real = pd.read_csv(real_p, sep='\t')
    return {
        'synthetic': [{'insert_frac': round(float(r.insert_frac), 4), 'ratio': round(float(r.ratio), 4),
                        'motif': r.motif} for r in synth.itertuples()],
        'real_slim': [{'insert_frac': round(float(r.insert_frac), 4), 'ratio': round(float(r.ratio), 4),
                        'gene': r.gene} for r in real.itertuples()],
        # 원 데이터 재적합 아님 — finding-dilution-law-real-slim-compound-incoherence.md에 기록된 계수
        'fit': {
            'synthetic': {'a': -0.292, 'b': 0.48, 'r2': 0.263},
            'real_slim': {'a': -1.579, 'b': 0.65, 'r2': 0.650},
        },
    }


@lru_cache(maxsize=1)
def splice_size_by_tissue() -> dict:
    """조직별 within-gene splice fraction(changed_aa/protein_length) 분포, exactly-2-iso 유전자."""
    p = VARSTRUCT / 'splice_size_brain_vs_muscle.json'
    if not p.exists():
        return {'error': 'splice size source file missing'}
    import json
    d = json.loads(p.read_text())
    if 'muscle_splice_fraction_values' not in d:
        return {'error': 'per-pair values not yet computed — rerun exp_splice_size_brain_vs_muscle.py'}
    return {
        'muscle': d['muscle_splice_fraction_values'],
        'brain': d['brain_splice_fraction_values'],
        'summary': {
            'muscle': d['muscle_splice_fraction'], 'brain': d['brain_splice_fraction'],
            'mwu_brain_gt_muscle_p': d['MWU_brain_gt_muscle_p'],
            'brain_over_muscle_median': d['brain_over_muscle_median'],
        },
    }


def _wilson_ci(count: int, n: int, z: float = 1.96):
    """비율의 Wilson score interval — n·frac만 있으면 되므로 raw per-pair 값 없이도 계산 가능
    (isolated subset처럼 aggregate만 남아있는 카테고리에 안전하게 적용)."""
    if n == 0:
        return None, None
    phat = count / n
    denom = 1 + z * z / n
    center = (phat + z * z / (2 * n)) / denom
    margin = z * np.sqrt(phat * (1 - phat) / n + z * z / (4 * n * n)) / denom
    return round(float(center - margin), 4), round(float(center + margin), 4)


def _bootstrap_mean_ci(values, n_boot=1000, seed=42):
    """raw per-pair 값이 있는 카테고리(all_microexon/all_nonmicro)에만 적용 가능한 평균 bootstrap CI.
    isolated subset은 aggregate(n, mean)만 남아있어 여긴 적용 불가 — 그 경우 None 반환."""
    if not values or len(values) < 2:
        return None, None
    arr = np.asarray(values, dtype=np.float64)
    rng = np.random.RandomState(seed)
    boot = rng.choice(arr, size=(n_boot, len(arr)), replace=True).mean(axis=1)
    return round(float(np.percentile(boot, 2.5)), 4), round(float(np.percentile(boot, 97.5)), 4)


@lru_cache(maxsize=1)
def microexon_summary() -> dict:
    """아주 작은(1-9aa) splice event — 빈도/spread/domain-overlap, isolated(전체 변화<=15aa) subset 강조.
    CI 정직성 원칙: raw per-pair 값이 있는 카테고리(all_*)만 평균에 bootstrap CI를 붙인다.
    isolated_* 는 원본 파일에 aggregate(n, mean)만 남아있어 평균 CI 계산이 불가능 — 대신 domain-changed
    비율은 n과 관측 비율만으로 계산 가능한 Wilson CI를 4개 카테고리 전부에 붙인다(재계산 아님, 유효한
    통계적으로 다른 방식)."""
    p = VARSTRUCT / 'microexon_protein.json'
    if not p.exists():
        return {'error': 'microexon source file missing'}
    import json
    d = json.loads(p.read_text())
    categories = ['all_microexon', 'all_nonmicro', 'isolated_microexon', 'isolated_nonmicro']
    has_per_pair = 'pairs_spread' in d
    spread_arr = np.array(d.get('pairs_spread', []))
    micro_mask = np.array(d.get('pairs_micro', []), dtype=bool)

    cats_out = {}
    for k in categories:
        if k not in d:
            continue
        c = dict(d[k])
        n = c['n']
        dom_count = round(c['frac_domain_changed'] * n)
        c['domain_changed_ci'] = _wilson_ci(dom_count, n)
        if has_per_pair and k == 'all_microexon':
            c['mean_spread_ci'] = _bootstrap_mean_ci(spread_arr[micro_mask].tolist())
        elif has_per_pair and k == 'all_nonmicro':
            c['mean_spread_ci'] = _bootstrap_mean_ci(spread_arr[~micro_mask].tolist())
        else:
            c['mean_spread_ci'] = (None, None)  # isolated subset: raw values not retained upstream
        cats_out[k] = c

    return {
        'categories': cats_out,
        'n_pairs': d.get('n_pairs'), 'n_novel_pairs': d.get('n_novel_pairs'),
        # n.s. 결과를 숨기지 않는다 — isolated subset 대조는 유의하지 않음(n=28 vs 9, 저검정력)
        'isolated_density_micro_gt_p': d.get('isolated_density_micro_gt_p'),
        'isolated_domain_micro_lt_p': d.get('isolated_domain_micro_lt_p'),
    }


def _gene_cluster_bootstrap_per_bin_rate(pos_bins, n_bins, n_boot=1000, seed=42):
    """domain_direction_size_matched.py의 gene_cluster_bootstrap_weighted_rate와 동일한 gene-level
    복원추출(같은 유전자의 aligned pair들이 상관되어 있으므로)을 쓰되, bin별 개별 aligned_rate CI를
    남긴다(원 함수는 bin-weighted 합산 rate 하나만 반환 — bin별 시각화엔 부족해 이 레이어에 추가)."""
    genes = pos_bins['gene'].to_numpy()
    uniq_genes = np.unique(genes)
    gene_to_rows = {g: np.where(genes == g)[0] for g in uniq_genes}
    aligned = (pos_bins['severity_score'].to_numpy() > 0).astype(float)
    bin_id = pos_bins['bin'].to_numpy()
    rng = np.random.default_rng(seed)
    rates = np.full((n_boot, n_bins), np.nan)
    for b in range(n_boot):
        sampled_genes = rng.choice(uniq_genes, size=len(uniq_genes), replace=True)
        rows = np.concatenate([gene_to_rows[g] for g in sampled_genes])
        r_aligned, r_bin = aligned[rows], bin_id[rows]
        for k in range(n_bins):
            mask = r_bin == k
            if mask.sum() > 0:
                rates[b, k] = r_aligned[mask].mean()
    return np.nanpercentile(rates, [2.5, 97.5], axis=0)  # shape (2, n_bins)


@lru_cache(maxsize=1)
def domain_direction_size_matched() -> dict:
    """edit 크기를 quintile로 통제해도 domain-completeness 방향 신호가 살아남는지(조직별).
    비닝/가중평균/부트스트랩 로직은 domain_direction_size_matched.py를 그대로 import(재구현 아님).
    Bin별 CI만 이 레이어에서 동일한 gene-cluster bootstrap 방식으로 추가(원 스크립트는 통합
    size-matched rate 하나에만 CI를 냈음 — "brain은 모든 bin에서 살아남는다"는 주장을 그림만으로
    확인하려면 bin별 CI가 필요)."""
    from domain_direction_size_matched import (
        N_BINS, gene_cluster_bootstrap_weighted_rate, load_domain_binary_pairs,
    )

    out = {}
    for tissue in ('muscle', 'brain'):
        p = SEVERITY_PAIRS / f'{tissue}_severity_pairs_scored.tsv'
        if not p.exists():
            out[tissue] = {'error': f'{p.name} missing'}
            continue
        df = load_domain_binary_pairs(tissue)
        pos = df[df['domain_diff'] > 0].copy()
        neg = df[df['domain_diff'] < 0].copy()

        quantiles = np.linspace(0, 1, N_BINS + 1)
        bin_edges = np.quantile(neg['size'], quantiles)
        bin_edges[0], bin_edges[-1] = -np.inf, np.inf
        neg['bin'] = pd.cut(neg['size'], bin_edges, labels=False, include_lowest=True)
        pos['bin'] = pd.cut(pos['size'], bin_edges, labels=False, include_lowest=True)
        bin_weights = neg['bin'].value_counts(normalize=True).sort_index().reindex(
            range(N_BINS), fill_value=0.0).to_numpy()

        pos_valid = pos.dropna(subset=['bin'])
        pos_valid = pos_valid[pos_valid['bin'].isin(range(N_BINS))]
        bin_ci_lo, bin_ci_hi = _gene_cluster_bootstrap_per_bin_rate(pos_valid, N_BINS)

        bins = []
        for k in range(N_BINS):
            neg_k, pos_k = neg[neg['bin'] == k], pos[pos['bin'] == k]
            bins.append({
                'bin': k,
                'decoupled_n': int(len(neg_k)),
                'decoupled_rate': round(float(np.mean(neg_k['severity_score'] > 0)), 4) if len(neg_k) else None,
                'aligned_n': int(len(pos_k)),
                'aligned_rate': round(float(np.mean(pos_k['severity_score'] > 0)), 4) if len(pos_k) else None,
                'aligned_rate_ci': ([round(float(bin_ci_lo[k]), 4), round(float(bin_ci_hi[k]), 4)]
                                     if bin_ci_lo[k] == bin_ci_lo[k] else None),
            })
        size_matched_rate, total_w = 0.0, 0.0
        for k in range(N_BINS):
            pos_k = pos_valid[pos_valid['bin'] == k]
            if len(pos_k) == 0 or bin_weights[k] == 0:
                continue
            size_matched_rate += bin_weights[k] * np.mean(pos_k['severity_score'] > 0)
            total_w += bin_weights[k]
        size_matched_rate = size_matched_rate / total_w if total_w else None

        boot = gene_cluster_bootstrap_weighted_rate(pos_valid, bin_edges, bin_weights)
        ci_lo, ci_hi = np.nanpercentile(boot, [2.5, 97.5])

        out[tissue] = {
            'bins': bins,
            'raw_aligned_rate': round(float(np.mean(pos['severity_score'] > 0)), 4),
            'raw_decoupled_rate': round(float(np.mean(neg['severity_score'] > 0)), 4),
            'size_matched_aligned_rate': round(float(size_matched_rate), 4) if size_matched_rate is not None else None,
            'size_matched_ci': [round(float(ci_lo), 4), round(float(ci_hi), 4)],
            'n_aligned': int(len(pos)), 'n_decoupled': int(len(neg)),
        }
    return out


def go_stage2_verification() -> dict:
    """brain672 GO 스크리닝(LR probe, 96개/25개 후보)의 상위 후보를 production MLP 5-seed
    앙상블 + gene-level bootstrap CI + gene-permutation null로 재검증한 stage-2 결과.
    [[finding-brain672-l30only-go-screen]]의 명시 caveat("LR 스크리닝은 최종 검증 아님")에
    대한 응답. 진행 중 백그라운드 실행 산출물이므로 캐시하지 않고 매 호출 재읽기."""
    p = LAYER_PROBE / 'stage2_go_verify_results.json'
    if not p.exists():
        return {'error': 'stage2 verification not yet run', 'terms': [], 'n_total': 0, 'n_done': 0}
    import json
    d = json.loads(p.read_text())
    terms = [{'go': go, **v} for go, v in d.items()]
    terms.sort(key=lambda t: -t['mlp_ensemble_auprc'])
    return {
        'terms': terms,
        'n_total': len(terms),
        'n_validated': sum(1 for t in terms if t['validated']),
    }


_ALT_SPLICING_DEMO_FILE = {
    'brain_672': 'alt_splicing_summary_brain_672.json',
    'muscle': 'alt_splicing_summary_muscle.json',
}
_UPLOADS_DIR = config.FLASK_ROOT / 'data' / 'uploads'
_JOB_ID_RE_SRC = r'^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$'


def active_alt_splicing_summary() -> dict:
    """활성 데이터셋(active_dataset)의 alternative-splicing 요약 — Analysis Hub "Your Dataset's
    Alternative Splicing" 동적 패널용. compute_alt_splicing_summary_generic.py 산출물을 그대로
    읽는다. 업로드 job의 산출물은 파이프라인 실행 중 계속 갱신될 수 있으므로 캐시하지 않는다
    (go_stage2_verification()과 동일한 이유)."""
    from prism_app_flask import active_dataset as ad

    active = ad.get_active()
    if not active:
        return {'status': 'no_active_dataset'}

    if active['kind'] == 'demo':
        fname = _ALT_SPLICING_DEMO_FILE.get(active['tissue'])
        p = config.INDEX_DIR / fname if fname else None
        if p is None or not p.exists():
            return {'status': 'not_precomputed', 'tissue': active['tissue']}
        import json
        return {'status': 'ok', 'source': 'demo', 'tissue': active['tissue'], **json.loads(p.read_text())}

    # uploaded
    import re
    job_id = active.get('job_id', '')
    if not re.match(_JOB_ID_RE_SRC, job_id):
        return {'status': 'no_active_dataset'}
    job_dir = _UPLOADS_DIR / job_id
    if not job_dir.is_dir():
        return {'status': 'no_active_dataset'}
    status_path = job_dir / 'status.json'
    if status_path.exists():
        import json
        pipeline_status = json.loads(status_path.read_text())
        if not pipeline_status.get('has_gtf', True):
            return {'status': 'no_gtf'}
    p = job_dir / 'alt_splicing_summary.json'
    if not p.exists():
        return {'status': 'not_yet_computed'}
    import json
    return {'status': 'ok', 'source': 'uploaded', **json.loads(p.read_text())}
