"""분석 허브 — gene/isoform 카트에서 push된 케이스를 메모와 함께 정리하는 개인 대시보드.
(예전엔 4개 모드 바로가기 랜딩이었으나, topbar nav와 중복되어 제거 — 카트/메모로 대체.)

+ 4개 alternative-splicing edit-size 발견(dilution law, brain/muscle splice size, microexon,
domain-direction size-matched) 시각화 섹션 — 카트/메모는 그대로 두고 추가만."""
from flask import Blueprint, jsonify, render_template

from prism_app_flask import active_dataset as ad
from prism_app_flask.data_layer import splicing_findings as sf

bp = Blueprint('analysis_home', __name__)


@bp.route('/analysis')
def home():
    # Gated for consistency with the other 3 tabs — the cart/memo + 4 splicing-findings panels
    # below don't yet vary per active dataset (planned: per-dataset alternative-splicing summary),
    # so any active dataset (demo or uploaded) is enough to pass, unlike Individual/BISECT's
    # brain-only gate.
    if ad.get_active() is None:
        return render_template('dataset_gate.html', reason='none', tab_name='Analysis Hub', active_dataset=None)
    return render_template('analysis_home.html')


@bp.route('/api/splicing/dilution')
def api_splicing_dilution():
    return jsonify(sf.dilution_law())


@bp.route('/api/splicing/splice_size')
def api_splicing_splice_size():
    return jsonify(sf.splice_size_by_tissue())


@bp.route('/api/splicing/microexon')
def api_splicing_microexon():
    return jsonify(sf.microexon_summary())


@bp.route('/api/splicing/domain_direction')
def api_splicing_domain_direction():
    return jsonify(sf.domain_direction_size_matched())


@bp.route('/api/go/stage2_verify')
def api_go_stage2_verify():
    return jsonify(sf.go_stage2_verification())


@bp.route('/api/analysis/alt_splicing_active')
def api_alt_splicing_active():
    return jsonify(sf.active_alt_splicing_summary())
