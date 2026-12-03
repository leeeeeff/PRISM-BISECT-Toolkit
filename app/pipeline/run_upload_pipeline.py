#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
run_upload_pipeline.py
=======================
Orchestrates the "upload your own isoform data" pipeline for a single job directory. Launched as a
detached subprocess by prism_app_flask/blueprints/mydata.py's POST /mydata/upload route — it must
run outside the request/response cycle because PRISM scoring alone takes minutes and gunicorn's
`run.sh prod` has a 120s request timeout (Tutorial Topic 01 §7 explains why scoring retrains rather
than loading a checkpoint). Progress is written to status.json for the browser to poll.

입력 (job-dir 안에 미리 저장돼 있어야 함, mydata.py가 업로드 시점에 씀):
  input.pep              (필수) TransDecoder 단백질 FASTA, 헤더 = 사용자 자신의 isoform id
  input.gtf / .gtf.gz    (선택) 사용자 IsoQuant/Bambu 정량 GTF — 있으면 canonical/domain_delta까지 계산

실행:
  python run_upload_pipeline.py --job-dir <dir>
"""
import argparse
import fcntl
import gzip
import json
import os
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
PREPROC = REPO_ROOT / 'hMuscle' / 'preprocessing'
VOCAB = REPO_ROOT / 'hMuscle' / 'results_isoform' / 'features' / 'domain_pfam_vocab.txt'
PFAM_HMM = REPO_ROOT / 'hMuscle' / 'data' / 'pfam' / 'Pfam-A.hmm'
UPLOADS_DIR = REPO_ROOT / 'prism_app_flask' / 'data' / 'uploads'
LOCKFILE = UPLOADS_DIR / '.pipeline.lock'

STAGES = ['parse_input', 'hmmscan', 'domain_matrix', 'canonical', 'esm2_pooled', 'esm2_layers',
          'axis_projection', 'domain_delta', 'alt_splicing_summary', 'triage_index', 'dtu',
          'covariates', 'prism_scoring', 'finalize']

SEVERITY_DIRECTION = REPO_ROOT / 'reports' / 'severity_pairs' / 'severity_direction_pretrained_L15L30.npy'

MIN_FREE_GPU_MIB = 4000  # ESM-2 t30_150M fwd pass + PRISM head fit comfortably under this


class PipelineError(Exception):
    pass


def pick_gpu(min_free_mib=MIN_FREE_GPU_MIB):
    """Pick the GPU with the most free memory right now via nvidia-smi, instead of a fixed
    hardcoded index — this pipeline shares the box with other jobs and a hardcoded device can end
    up pointed at whichever GPU happens to be saturated. Raises PipelineError (caught by the
    per-stage error handling in main()) rather than silently running on an overloaded GPU."""
    out = subprocess.run(
        ['nvidia-smi', '--query-gpu=index,memory.free', '--format=csv,noheader,nounits'],
        capture_output=True, text=True, timeout=10, check=True).stdout
    gpus = [(int(idx), int(free)) for idx, free in
            (line.split(',') for line in out.strip().splitlines())]
    if not gpus:
        raise PipelineError('nvidia-smi returned no GPUs')
    best_idx, best_free = max(gpus, key=lambda x: x[1])
    if best_free < min_free_mib:
        raise PipelineError(
            f'no GPU with >= {min_free_mib} MiB free (best: gpu{best_idx} has {best_free} MiB free)')
    return str(best_idx)


def _now():
    return datetime.now(timezone.utc).isoformat()


class StatusWriter:
    def __init__(self, path, has_gtf):
        self.path = path
        self.state = {
            'started_at': _now(), 'has_gtf': has_gtf, 'current_stage': None,
            'done': False, 'error': None, 'n_isoforms': None,
            'stages': {s: {'status': 'pending'} for s in STAGES},
        }
        self._write()

    def _write(self):
        tmp = self.path.with_suffix('.tmp')
        tmp.write_text(json.dumps(self.state, indent=2))
        os.replace(tmp, self.path)

    def start(self, stage):
        self.state['current_stage'] = stage
        self.state['stages'][stage] = {'status': 'running', 'started_at': _now()}
        self._write()

    def finish(self, stage, detail=None):
        self.state['stages'][stage] = {'status': 'done', 'finished_at': _now(), 'detail': detail}
        self._write()

    def skip(self, stage, reason):
        self.state['stages'][stage] = {'status': 'skipped', 'reason': reason}
        self._write()

    def fail(self, stage, msg):
        self.state['stages'][stage] = {'status': 'error', 'error': msg}
        self.state['error'] = f'{stage}: {msg}'
        self.state['done'] = True
        self._write()

    def complete(self, n_isoforms):
        self.state['done'] = True
        self.state['n_isoforms'] = n_isoforms
        self._write()


def run_step(cmd, log_path, env=None):
    full_env = os.environ.copy()
    full_env.update(env or {})
    with open(log_path, 'w') as f:
        result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=full_env, cwd=str(PREPROC))
    if result.returncode != 0:
        tail = log_path.read_text()[-2000:]
        raise PipelineError(f'{" ".join(str(c) for c in cmd)} failed (exit {result.returncode}):\n{tail}')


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
    """gene_name (fallback gene_id) per transcript, restricted to keep_ids (the pep's own isoform
    ids). Matches whichever of transcript_name / transcript_id / version-stripped transcript_id
    the caller's ids actually use — a pep pipeline may key on either convention (brain's own data
    uses transcript_name "GENE-201"; a plain TransDecoder/ENST pipeline uses transcript_id), and
    guessing wrong silently drops every gene match (verified against a real GTF slice this
    session: transcript_name-only matching produced 0/5 gene matches for ENST-keyed pep headers)."""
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


def build_results_json(job_dir, iso_ids, gene_names, has_gtf):
    import numpy as np

    scores = np.load(job_dir / 'score_matrix.npy')
    with open(job_dir / 'score_matrix_meta.json') as f:
        meta = json.load(f)
    go_terms = meta['go_terms']
    go_keys = list(go_terms.keys())

    Z = np.load(job_dir / 'Z_axis.npy')  # (N, 30, 8)
    axis_pos = Z.mean(axis=1)  # (N, 8)

    cov = np.load(job_dir / 'covariates.npz')
    cov_vals, cov_names = cov['values'], list(cov['names'])

    domain_delta = None
    if has_gtf and (job_dir / 'domain_delta.npy').exists():
        domain_delta = np.load(job_dir / 'domain_delta.npy')

    rows = []
    for i, iso_id in enumerate(iso_ids):
        s = scores[i]
        order = list(np.argsort(-s)[:3])
        row = {
            'isoform_id': iso_id,
            'gene': gene_names[i] if gene_names else None,
            'top_go': [{'go': go_keys[j], 'name': go_terms[go_keys[j]], 'score': round(float(s[j]), 4)}
                       for j in order],
            'all_go_scores': {go_keys[j]: round(float(s[j]), 4) for j in range(len(go_keys))},
            'axis_position': [round(float(x), 3) for x in axis_pos[i]],
            'covariates': {cov_names[j]: (None if np.isnan(cov_vals[i, j]) else round(float(cov_vals[i, j]), 4))
                           for j in range(len(cov_names))},
        }
        if domain_delta is not None:
            d = domain_delta[i]
            row['domain_delta_nonzero'] = bool(np.any(d != 0))
            row['domain_delta_n_changed'] = int(np.abs(d).sum())
        rows.append(row)

    out = {'go_terms': go_terms, 'isoforms': rows}

    dtu_path = job_dir / 'dtu.tsv'
    if dtu_path.exists():
        out['dtu_summary'] = _summarize_dtu(dtu_path)

    (job_dir / 'results.json').write_text(json.dumps(out, indent=2))


def _summarize_dtu(dtu_path):
    """dtu.tsv(compute_dtu_generic.py 출력) -> results.json 에 붙일 요약 + top significant genes.
    isoform 단위 row 를 (gene,condition) 쌍으로 축약(pvalue는 그 쌍 안에서 전부 동일값)."""
    import csv as _csv
    pairs = {}  # (gene, condition) -> {pvalue, isoforms: [{id, delta_IF}]}
    conditions = set()
    with open(dtu_path) as f:
        for row in _csv.DictReader(f, delimiter='\t'):
            key = (row['gene_id'], row['condition'])
            conditions.add(row['condition'])
            p = pairs.setdefault(key, {'pvalue': float(row['pvalue']), 'isoforms': []})
            p['isoforms'].append({'id': row['isoform_id'], 'delta_IF': float(row['delta_IF'])})

    sig = [(gene, cond, p['pvalue'], p['isoforms']) for (gene, cond), p in pairs.items() if p['pvalue'] < 0.05]
    sig.sort(key=lambda x: x[2])
    top = []
    for gene, cond, pval, isoforms in sig[:20]:
        dom = max(isoforms, key=lambda x: abs(x['delta_IF']))
        top.append({'gene': gene, 'condition': cond, 'pvalue': round(pval, 6),
                    'dominant_shift_isoform': dom['id'], 'delta_IF': round(dom['delta_IF'], 4)})

    return {
        'conditions': sorted(conditions),
        'n_genes_tested': len({g for g, _ in pairs}),
        'n_sig_pairs': len(sig),
        'top_significant': top,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--job-dir', required=True)
    args = ap.parse_args()
    job_dir = Path(args.job_dir).resolve()
    log_dir = job_dir / 'logs'
    log_dir.mkdir(exist_ok=True)

    pep_path = job_dir / 'input.pep'
    gtf_path = job_dir / 'input.gtf'
    if not gtf_path.exists():
        gtf_path = job_dir / 'input.gtf.gz'
    has_gtf = gtf_path.exists()

    status = StatusWriter(job_dir / 'status.json', has_gtf)

    UPLOADS_DIR.mkdir(parents=True, exist_ok=True)
    lock_f = open(LOCKFILE, 'w')

    try:
        status.state['current_stage'] = 'waiting_for_gpu_lock'
        status._write()
        fcntl.flock(lock_f, fcntl.LOCK_EX)  # serialize pipeline runs across concurrent uploads (shared GPU)

        gpu_id = pick_gpu()
        gpu_env = {'CUDA_VISIBLE_DEVICES': gpu_id, 'OMP_NUM_THREADS': '4', 'MKL_NUM_THREADS': '4'}

        import numpy as np

        status.start('parse_input')
        iso_ids = parse_pep_headers(pep_path)
        N = len(iso_ids)
        np.save(job_dir / 'iso_ids.npy', np.array(iso_ids, dtype=object))
        gene_names = None
        if has_gtf:
            gene_of = extract_gtf_gene_map(gtf_path, iso_ids)
            gene_names = [gene_of.get(i, i) for i in iso_ids]
            np.save(job_dir / 'gene_names.npy', np.array(gene_names, dtype=object))
            status.finish('parse_input', f'{N} isoforms, {len(gene_of)} gene-matched from GTF')
        else:
            status.finish('parse_input', f'{N} isoforms, no GTF (per-isoform mode)')

        status.start('hmmscan')
        domtbl = job_dir / 'hmmscan_out.domtblout'
        run_step(['nice', '-n', '10', 'hmmscan', '--cut_ga', '--cpu', '4',
                  '--domtblout', str(domtbl), str(PFAM_HMM), str(pep_path)],
                 log_dir / 'hmmscan.log')
        status.finish('hmmscan')

        status.start('domain_matrix')
        domain_matrix = job_dir / 'domain_matrix.npy'
        run_step([sys.executable, str(PREPROC / 'parse_hmmscan_generic.py'),
                  '--domtblout', str(domtbl), '--iso-ids', str(job_dir / 'iso_ids.npy'),
                  '--out', str(domain_matrix), '--vocab', str(VOCAB)],
                 log_dir / 'domain_matrix.log')
        status.finish('domain_matrix')

        canonical_ref = job_dir / 'canonical_reference.tsv'
        if has_gtf:
            status.start('canonical')
            run_step([sys.executable, str(PREPROC / 'build_canonical_reference_generic.py'),
                      '--gtf', str(gtf_path), '--iso-ids', str(job_dir / 'iso_ids.npy'),
                      '--gene-names', str(job_dir / 'gene_names.npy'), '--pep', str(pep_path),
                      '--out', str(canonical_ref)],
                     log_dir / 'canonical.log')
            status.finish('canonical')
        else:
            status.skip('canonical', 'no GTF uploaded')

        status.start('esm2_pooled')
        pooled = job_dir / 'esm2_pooled.npy'
        run_step([sys.executable, str(PREPROC / 'compute_esm2_embeddings.py'),
                  '--pep_file', str(pep_path), '--iso_list', str(job_dir / 'iso_ids.npy'),
                  '--output', str(pooled)],
                 log_dir / 'esm2_pooled.log', env=gpu_env)
        status.finish('esm2_pooled')

        status.start('esm2_layers')
        layer_dir = job_dir / 'esm2_layers'
        layer_dir.mkdir(exist_ok=True)
        run_step([sys.executable, str(PREPROC / 'compute_esm2_all_layers_generic.py'),
                  '--pep_file', str(pep_path), '--iso_list', str(job_dir / 'iso_ids.npy'),
                  '--out_dir', str(layer_dir)],
                 log_dir / 'esm2_layers.log', env=gpu_env)
        status.finish('esm2_layers')

        status.start('axis_projection')
        z_path = job_dir / 'Z_axis.npy'
        run_step([sys.executable, str(PREPROC / 'apply_axis_projection.py'),
                  '--layer-dir', str(layer_dir), '--out', str(z_path)],
                 log_dir / 'axis_projection.log')
        status.finish('axis_projection')

        domain_delta_path = job_dir / 'domain_delta.npy'
        if has_gtf:
            status.start('domain_delta')
            run_step([sys.executable, str(PREPROC / 'build_domain_delta_generic.py'),
                      '--domain-matrix', str(domain_matrix), '--canonical-ref', str(canonical_ref),
                      '--iso-ids', str(job_dir / 'iso_ids.npy'), '--gene-ids', str(job_dir / 'gene_names.npy'),
                      '--out', str(domain_delta_path)],
                     log_dir / 'domain_delta.log')
            status.finish('domain_delta')
        else:
            status.skip('domain_delta', 'no GTF uploaded')

        alt_splicing_path = job_dir / 'alt_splicing_summary.json'
        if has_gtf:
            status.start('alt_splicing_summary')
            layer15 = layer_dir / 'esm2_layer_15_t30_150M.npy'
            layer30 = layer_dir / 'esm2_layer_30_t30_150M.npy'
            cmd = [sys.executable, str(PREPROC / 'compute_alt_splicing_summary_generic.py'),
                   '--pep', str(pep_path), '--iso-ids', str(job_dir / 'iso_ids.npy'),
                   '--gene-ids', str(job_dir / 'gene_names.npy'), '--canonical-ref', str(canonical_ref),
                   '--domain-delta', str(domain_delta_path), '--out', str(alt_splicing_path)]
            if layer15.exists() and layer30.exists() and SEVERITY_DIRECTION.exists():
                cmd += ['--layer15', str(layer15), '--layer30', str(layer30),
                        '--severity-direction', str(SEVERITY_DIRECTION)]
            run_step(cmd, log_dir / 'alt_splicing_summary.log')
            status.finish('alt_splicing_summary')
        else:
            status.skip('alt_splicing_summary', 'no GTF uploaded (no gene grouping possible)')

        if has_gtf:
            status.start('triage_index')
            run_step([sys.executable, str(PREPROC / 'build_triage_index_generic.py'),
                      '--job-dir', str(job_dir)],
                     log_dir / 'triage_index.log')
            status.finish('triage_index')
        else:
            status.skip('triage_index', 'no GTF uploaded (no canonical reference to anchor against)')

        dtu_manifest_path = job_dir / 'dtu_manifest.json'
        if has_gtf and dtu_manifest_path.exists():
            manifest = json.loads(dtu_manifest_path.read_text())
            status.start('dtu')
            dtu_path = job_dir / 'dtu.tsv'
            cmd = [sys.executable, str(PREPROC / 'compute_dtu_generic.py'),
                   '--iso-ids', str(job_dir / 'iso_ids.npy'),
                   '--gene-ids', str(job_dir / 'gene_names.npy'), '--out', str(dtu_path)]
            for entry in manifest:
                cmd += ['--condition', f"{entry['label']}={job_dir / entry['file']}"]
            run_step(cmd, log_dir / 'dtu.log')
            status.finish('dtu')
        else:
            status.skip('dtu', 'no DTU condition files uploaded' if has_gtf else 'no GTF uploaded')

        status.start('covariates')
        cov_path = job_dir / 'covariates.npz'
        run_step([sys.executable, str(PREPROC / 'compute_sequence_covariates_generic.py'),
                  '--pep', str(pep_path), '--iso-ids', str(job_dir / 'iso_ids.npy'), '--out', str(cov_path)],
                 log_dir / 'covariates.log')
        status.finish('covariates')

        status.start('prism_scoring')
        score_path = job_dir / 'score_matrix.npy'
        go_set_path = job_dir / 'go_set.txt'
        go_set = go_set_path.read_text().strip() if go_set_path.exists() else None
        scoring_cmd = [sys.executable, str(PREPROC / 'score_new_isoforms.py'),
                       '--embeddings', str(pooled), '--iso-ids', str(job_dir / 'iso_ids.npy'),
                       '--out', str(score_path)]
        if go_set:
            scoring_cmd += ['--go-set', go_set]
        run_step(scoring_cmd, log_dir / 'prism_scoring.log', env=gpu_env)
        status.finish('prism_scoring')

        status.start('finalize')
        build_results_json(job_dir, iso_ids, gene_names, has_gtf)
        status.finish('finalize')

        status.complete(N)

    except Exception as e:
        stage = status.state.get('current_stage') or 'unknown'
        status.fail(stage, str(e))
    finally:
        try:
            fcntl.flock(lock_f, fcntl.LOCK_UN)
        except Exception:
            pass
        lock_f.close()


if __name__ == '__main__':
    main()
