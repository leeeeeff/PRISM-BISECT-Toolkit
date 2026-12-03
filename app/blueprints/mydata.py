"""내 데이터 분석 — tissue 프리셋 → 핵심 지표 한 페이지 요약 + 업로드한 본인 데이터 채점."""
import csv
import io
import json
import re
import subprocess
import sys
import uuid
import zipfile

from flask import Blueprint, Response, jsonify, render_template, request
from werkzeug.utils import secure_filename

from prism_app_flask import active_dataset as ad
from prism_app_flask import config
from prism_app_flask.data_layer import dataset_summary as ds
from prism_app_flask.data_layer import module_landscape as ml

bp = Blueprint('mydata', __name__)

TISSUE_OPTIONS = [
    {'key': 'brain_672', 'label': 'Brain · 672 GO',
     'desc': '63,994 transcripts (genome-wide GENCODE) · brain 8 cell-type DTU'},
    {'key': 'muscle', 'label': 'Muscle · 18 GO', 'desc': '36,748 transcripts · muscle preset'},
]

# Public ENCODE4 long-read pilots, run end-to-end through this app's own upload pipeline
# (hMuscle/data/sra_supplement/encode4_{brain,heart}_pilot/, see
# [[project_encode4_brain_pilot_inflight]] memory) — precompute/build_public_demo_from_upload.py
# reshapes their job_dir output (iso_ids/gene_names/score_matrix.npy) into the same 4-file
# TISSUES-dict shape as brain_672/muscle, so they get the *full* dashboard (triage/GO-dist/
# novel-GO/structural-type/module-landscape) via the normal demo path, not the simplified
# upload-results table. No DTU (single bulk sample, no condition groups — same as 'muscle').
# Deliberately a separate list from TISSUE_OPTIONS (not merged): these are single-sample public
# pilots, not the curated production universe — active_dataset.supports_deep_view() correctly
# still gates Individual/BISECT deep-dive off for them (only brain_672 has that built).
PUBLIC_TISSUE_OPTIONS = [
    {'key': 'encode4_brain', 'label': 'ENCODE4 Brain (public long-read)',
     'desc': 'ENCSR307SHM · ONT · 24,307 isoforms — full FASTQ→PRISM pipeline, 18 GO'},
    {'key': 'encode4_heart', 'label': 'ENCODE4 Heart (public long-read)',
     'desc': 'ENCSR575LWI · PacBio HiFi · 24,386 isoforms — full FASTQ→PRISM pipeline, 18 GO'},
]

# ── Upload pipeline (Tutorial Topic 01 §7 walked through as a web flow instead of CLI) ──────
UPLOADS_DIR = config.FLASK_ROOT / 'data' / 'uploads'
PIPELINE_SCRIPT = config.ROOT / 'prism_app_flask' / 'pipeline' / 'run_upload_pipeline.py'
_JOB_ID_RE = re.compile(r'^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$')
_PEP_EXTS = ('.pep', '.fa', '.fasta')
_GTF_EXTS = ('.gtf', '.gtf.gz')

# Clarify that the universe is a transcript-annotation set, not a tissue-expressed subset.
UNIVERSE_NOTE = ('Note: "brain·672" refers to evaluation under brain DTU conditions; the isoform set '
                 'itself is the genome-wide GENCODE transcriptome (63,994) — not a tissue-restricted subset.')


@bp.route('/mydata')
def home():
    tissue = request.args.get('tissue', 'brain_672')
    return render_template('mydata.html', tissues=TISSUE_OPTIONS, active=tissue,
                           universe_note=UNIVERSE_NOTE, active_dataset=ad.get_active(),
                           public_tissues=PUBLIC_TISSUE_OPTIONS)


# ── Active dataset — shared session state read by Analysis Hub / Individual / BISECT too ────────
@bp.route('/mydata/activate_demo', methods=['POST'])
def activate_demo():
    data = request.get_json(silent=True) or {}
    tissue = data.get('tissue')
    valid = {t['key'] for t in TISSUE_OPTIONS} | {t['key'] for t in PUBLIC_TISSUE_OPTIONS}
    if tissue not in valid:
        return jsonify({'error': f'unknown tissue {tissue!r}'}), 400
    ad.set_demo(tissue)
    return jsonify({'ok': True, 'active_dataset': ad.get_active()})


@bp.route('/mydata/activate_uploaded', methods=['POST'])
def activate_uploaded():
    data = request.get_json(silent=True) or {}
    job_id = data.get('job_id', '')
    if _job_dir(job_id) is None:
        return jsonify({'error': 'unknown job'}), 404
    ad.set_uploaded(job_id)
    return jsonify({'ok': True, 'active_dataset': ad.get_active()})


@bp.route('/api/summary/<tissue>')
def api_summary(tissue: str):
    try:
        thr = float(request.args.get('threshold', 0.5))
    except ValueError:
        thr = 0.5
    try:
        return jsonify(ds.summarize(tissue, thr))
    except KeyError:
        return jsonify({'error': f'unknown tissue {tissue!r}'}), 404


# ── GO-Score space explorer (brain_672 전용 참조 그림 3종) ───────────────────
_UMAP_COLOR_BY = ('max_go', 'isoform_type', 'scenario', 'max_score', 'max_go_sub')


def _parse_cluster_id():
    raw = request.args.get('cluster_id')
    if raw is None or raw == '':
        return None
    try:
        return int(raw)
    except ValueError:
        return None


@bp.route('/api/umap')
def api_umap():
    color_by = request.args.get('color_by', 'max_go')
    if color_by not in _UMAP_COLOR_BY:
        color_by = 'max_go'
    space = request.args.get('space', 'go_score')
    if space not in ds.UMAP_SPACES:
        space = 'go_score'
    return jsonify(ds.umap_points(color_by, space, cluster_id=_parse_cluster_id()))


# "Selected isoform list" 버튼용 — UMAP 범례에서 현재 켜져 있는("color on") 카테고리 전부(콤마
# 구분, 클러스터 여러 개 동시 선택 가능)에 대한 아이소폼 목록. format=csv 로 다운로드.
@bp.route('/api/umap/isoforms')
def api_umap_isoforms():
    color_by = request.args.get('color_by', 'max_go')
    if color_by not in _UMAP_COLOR_BY:
        color_by = 'max_go'
    space = request.args.get('space', 'go_score')
    if space not in ds.UMAP_SPACES:
        space = 'go_score'
    values = [v for v in request.args.get('values', '').split(',') if v != '']
    result = ds.umap_isoform_list(color_by, values, space, cluster_id=_parse_cluster_id())
    if 'error' in result:
        return jsonify(result), 404
    if request.args.get('format') == 'csv':
        rows = result['isoforms']
        buf = io.StringIO()
        if rows:
            w = csv.DictWriter(buf, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        fname = f"umap_{color_by}_{'-'.join(values)}".replace(' ', '_').replace('/', '-') + '.csv'
        return Response(buf.getvalue(), mimetype='text/csv',
                         headers={'Content-Disposition': f'attachment; filename="{fname}"'})
    return jsonify(result)


# GO term score distribution, overlaid per gene — dropdown lists every GO term the MLP was
# trained on for this tissue; picking one shows each gene's (isoform>=2) score distribution
# for that column, all overlaid on one plot.
@bp.route('/api/summary/<tissue>/go_terms')
def api_go_terms(tissue: str):
    try:
        return jsonify(ds.go_term_list(tissue))
    except KeyError:
        return jsonify({'error': f'unknown tissue {tissue!r}'}), 404


@bp.route('/api/summary/<tissue>/go_distribution')
def api_go_distribution(tissue: str):
    go_id = request.args.get('go_id', '')
    if not go_id:
        return jsonify({'error': 'go_id required'}), 400
    try:
        result = ds.go_term_distribution(tissue, go_id)
    except KeyError:
        return jsonify({'error': f'unknown tissue {tissue!r}'}), 404
    if 'error' in result:
        return jsonify(result), 404
    return jsonify(result)


# GO term score distribution·by gene 위의 4개 하이라이트 criterion(top-score isoform's gene /
# top-variance gene / single-isoform high-score genes / top-mean genes) — color on/off 토글용.
@bp.route('/api/summary/<tissue>/go_distribution/highlights')
def api_go_distribution_highlights(tissue: str):
    go_id = request.args.get('go_id', '')
    if not go_id:
        return jsonify({'error': 'go_id required'}), 400
    try:
        result = ds.go_term_gene_highlights(tissue, go_id)
    except KeyError:
        return jsonify({'error': f'unknown tissue {tissue!r}'}), 404
    if 'error' in result:
        return jsonify(result), 404
    return jsonify(result)


# Existing-annotation-vs-PRISM Venn — region click → its (gene, GO term) pairs, isoform-attributed.
# Lazy on-click fetch (same pattern as quick_case_detail/domain_architecture) — the aggregate counts
# already come back with /api/summary, this only runs when a region is actually opened.
@bp.route('/api/summary/<tissue>/novel_go_region')
def api_novel_go_region(tissue: str):
    region = request.args.get('region', '')
    if region not in ds.NOVEL_GO_REGIONS:
        return jsonify({'error': f'region must be one of {ds.NOVEL_GO_REGIONS}'}), 400
    try:
        thr = float(request.args.get('threshold', 0.5))
    except ValueError:
        thr = 0.5
    try:
        hiconf = float(request.args.get('hiconf_threshold', 0.7))
    except ValueError:
        hiconf = 0.7
    result = ds.novel_go_region_isoforms(tissue, region, thr, hiconf)
    if 'error' in result:
        return jsonify(result), 404
    return jsonify(result)


# /mydata triage ranked-list — supersedes the S1-S4 donut (docs/mydata_triage_design.md §3, §7).
@bp.route('/api/summary/<tissue>/triage_ranked')
def api_triage_ranked(tissue: str):
    try:
        thr = float(request.args.get('threshold', 0.5))
    except ValueError:
        thr = 0.5
    try:
        hiconf = float(request.args.get('hiconf_threshold', 0.7))
    except ValueError:
        hiconf = 0.7
    consequence = request.args.get('consequence', '')
    structural_type = request.args.get('structural_type', '')
    sort = request.args.get('sort', 'consequence')
    if sort not in ds.TRIAGE_SORTS:
        sort = 'consequence'
    try:
        cap = int(request.args.get('cap', 500))
    except ValueError:
        cap = 500
    try:
        result = ds.triage_ranked(tissue, thr, hiconf, consequence, structural_type, sort, cap)
    except KeyError:
        return jsonify({'error': f'unknown tissue {tissue!r}'}), 404
    return jsonify(result)


@bp.route('/api/module_landscape/bubble')
def api_module_bubble():
    return jsonify({'modules': ml.bubble_data(), 'meta': ml.bubble_meta()})


@bp.route('/api/module_landscape/corr')
def api_module_corr():
    d = ml.corr_matrix()
    if d is None:
        return jsonify({'error': 'correlation matrix unavailable'}), 404
    return jsonify(d)


# ── Upload your own data ──────────────────────────────────────────────────────────────────
# pep (required, TransDecoder protein FASTA) + gtf (optional, your own IsoQuant/Bambu GTF) ->
# a detached background pipeline (prism_app_flask/pipeline/run_upload_pipeline.py, same 6 generic
# scripts as Tutorial Topic 01 §7) -> status.json polled by the browser -> results.json.
# Runs outside the request/response cycle because PRISM scoring alone takes minutes and
# run.sh prod's gunicorn timeout is 120s.
#
# DTU (optional, needs gtf): >=2 condition quant files, matched 1:1 with dtu_labels (JSON array,
# same order/count as the dtu_files list) — each a plain 2-column TSV(transcript_id, count/TPM),
# any quantifier. Written as dtu_manifest.json for run_upload_pipeline.py's 'dtu' stage
# (hMuscle/preprocessing/compute_dtu_generic.py, gene-level chi-square one-vs-rest per condition).
_QUANT_EXTS = ('.tsv', '.tsv.gz', '.csv', '.txt')

# GO set (optional) — which validated term panel to score against. Catalog is the single source
# of truth for both this dropdown and score_new_isoforms.py's --go-set (hMuscle/preprocessing/
# score_new_isoforms.py::load_go_set reads the same file). Default (unset) = muscle_18_flagship,
# same as before this option existed — no behavior change for anyone who doesn't pick one.
GO_SET_CATALOG_PATH = config.ROOT / 'hMuscle' / 'data' / 'validated_go_sets.json'


def _load_go_set_catalog():
    if not GO_SET_CATALOG_PATH.exists():
        return {}
    return json.loads(GO_SET_CATALOG_PATH.read_text()).get('sets', {})


@bp.route('/api/go_sets')
def api_go_sets():
    catalog = _load_go_set_catalog()
    return jsonify([
        {'key': k, 'label': v['label'], 'n_terms': v['n_terms'], 'namespace': v.get('namespace', 'BP'),
         'validation_summary': v.get('validation_summary', '')}
        for k, v in catalog.items()
    ])


@bp.route('/mydata/upload', methods=['POST'])
def upload():
    pep_file = request.files.get('pep')
    if pep_file is None or pep_file.filename == '':
        return jsonify({'error': 'protein FASTA (field "pep") is required'}), 400
    pep_name = secure_filename(pep_file.filename)
    if not pep_name.lower().endswith(_PEP_EXTS):
        return jsonify({'error': f'pep file must end in one of {_PEP_EXTS}'}), 400

    gtf_file = request.files.get('gtf')
    gtf_name = None
    if gtf_file is not None and gtf_file.filename != '':
        gtf_name = secure_filename(gtf_file.filename)
        if not gtf_name.lower().endswith(_GTF_EXTS):
            return jsonify({'error': f'gtf file must end in one of {_GTF_EXTS}'}), 400

    go_set = request.form.get('go_set', '').strip() or None
    if go_set is not None and go_set not in _load_go_set_catalog():
        return jsonify({'error': f'unknown go_set {go_set!r}'}), 400

    dtu_files = [f for f in request.files.getlist('dtu_files') if f.filename != '']
    dtu_labels = [s for s in json.loads(request.form.get('dtu_labels', '[]')) if s]
    if dtu_files:
        if gtf_name is None:
            return jsonify({'error': 'DTU condition files require a GTF (needed for gene grouping)'}), 400
        if len(dtu_files) < 2:
            return jsonify({'error': f'DTU needs >=2 condition files, got {len(dtu_files)}'}), 400
        if len(dtu_labels) != len(dtu_files):
            return jsonify({'error': f'{len(dtu_labels)} labels for {len(dtu_files)} files — must match 1:1'}), 400
        for f in dtu_files:
            if not secure_filename(f.filename).lower().endswith(_QUANT_EXTS):
                return jsonify({'error': f'DTU quant file must end in one of {_QUANT_EXTS} (got {f.filename})'}), 400

    job_id = str(uuid.uuid4())
    job_dir = UPLOADS_DIR / job_id
    job_dir.mkdir(parents=True, exist_ok=False)

    pep_file.save(str(job_dir / 'input.pep'))
    if gtf_name is not None:
        out_name = 'input.gtf.gz' if gtf_name.lower().endswith('.gz') else 'input.gtf'
        gtf_file.save(str(job_dir / out_name))
    if go_set is not None:
        (job_dir / 'go_set.txt').write_text(go_set)

    if dtu_files:
        manifest = []
        for i, (label, f) in enumerate(zip(dtu_labels, dtu_files)):
            fname = f'dtu_condition_{i}.tsv'
            f.save(str(job_dir / fname))
            manifest.append({'label': label, 'file': fname})
        (job_dir / 'dtu_manifest.json').write_text(json.dumps(manifest))

    # detached: survives this request completing and gunicorn worker recycling (no threading —
    # this codebase has no background-job infra, subprocess+status-file is the simplest fit here)
    subprocess.Popen(
        [sys.executable, str(PIPELINE_SCRIPT), '--job-dir', str(job_dir)],
        cwd=str(config.ROOT), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        start_new_session=True,
    )
    return jsonify({'job_id': job_id})


# Processed-data path: for a user who already ran prism-bisect-toolkit/ on their own server/GPU
# (see prism-bisect-toolkit/README.md) — no heavy compute here, just unzip + validate the manifest
# that 04_analysis/finalize_results_generic.py produces, then activate it immediately (synchronous,
# no status.json polling needed since there's no pipeline left to run).
_ZIP_REQUIRED = ('iso_ids.npy', 'score_matrix.npy', 'score_matrix_meta.json', 'Z_axis.npy',
                 'covariates.npz', 'results.json')


@bp.route('/mydata/upload_zip', methods=['POST'])
def upload_zip():
    zip_file = request.files.get('zip')
    if zip_file is None or zip_file.filename == '':
        return jsonify({'error': 'processed-results zip (field "zip") is required'}), 400
    if not secure_filename(zip_file.filename).lower().endswith('.zip'):
        return jsonify({'error': 'file must be a .zip'}), 400

    job_id = str(uuid.uuid4())
    job_dir = UPLOADS_DIR / job_id
    job_dir.mkdir(parents=True, exist_ok=False)
    zip_path = job_dir / 'upload.zip'
    zip_file.save(str(zip_path))

    try:
        with zipfile.ZipFile(zip_path) as zf:
            names = set(zf.namelist())
            missing = [f for f in _ZIP_REQUIRED if f not in names]
            if missing:
                return jsonify({'error': f'zip is missing required file(s): {", ".join(missing)} — '
                                         'was this produced by prism-bisect-toolkit/04_analysis/run.sh?'}), 400
            # zip-slip guard: reject any member that would extract outside job_dir
            for member in names:
                if not (job_dir / member).resolve().is_relative_to(job_dir.resolve()):
                    return jsonify({'error': f'zip contains an unsafe path: {member}'}), 400
            zf.extractall(job_dir)
    except zipfile.BadZipFile:
        return jsonify({'error': 'not a valid zip file'}), 400

    ad.set_uploaded(job_id)
    return jsonify({'job_id': job_id})


def _job_dir(job_id: str):
    if not _JOB_ID_RE.match(job_id):
        return None
    d = UPLOADS_DIR / job_id
    return d if d.is_dir() else None


@bp.route('/mydata/upload/<job_id>/status')
def upload_status(job_id: str):
    d = _job_dir(job_id)
    if d is None:
        return jsonify({'error': 'unknown job'}), 404
    status_path = d / 'status.json'
    if not status_path.exists():
        return jsonify({'current_stage': 'starting', 'done': False, 'error': None})
    return Response(status_path.read_text(), mimetype='application/json')


@bp.route('/mydata/upload/<job_id>/results')
def upload_results(job_id: str):
    d = _job_dir(job_id)
    if d is None:
        return jsonify({'error': 'unknown job'}), 404
    results_path = d / 'results.json'
    if not results_path.exists():
        return jsonify({'error': 'not ready'}), 404
    return Response(results_path.read_text(), mimetype='application/json')
