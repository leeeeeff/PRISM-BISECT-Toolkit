"""BISECT 분석 — 아이소폼 스위치 케이스 탐색기 + tier/mechanism."""
from flask import Blueprint, jsonify, render_template, request

from prism_app_flask import active_dataset as ad
from prism_app_flask.data_layer import bisect_cases as bc

bp = Blueprint('bisect', __name__)


def _gate():
    active = ad.get_active()
    if active is None:
        return render_template('dataset_gate.html', reason='none', tab_name='BISECT', active_dataset=None)
    if not ad.supports_deep_view(active):
        return render_template('dataset_gate.html', reason='unsupported', tab_name='BISECT', active_dataset=active)
    return None


def _gate_json():
    """JSON counterpart of _gate() — see individual.py's _gate_json() for why this matters even
    though the page-level gate already blocks normal navigation here."""
    active = ad.get_active()
    if active is None:
        return jsonify({'error': 'no active dataset — pick one in My Data first'}), 409
    if not ad.supports_deep_view(active):
        return jsonify({'error': f'BISECT is brain_672-only; active dataset '
                                  f"({active.get('tissue') or 'uploaded'}) doesn't support it"}), 409
    return None


@bp.route('/bisect')
def home():
    # BISECT's DTU cases are brain-celltype-specific infrastructure today — same gate as Individual.
    gate = _gate()
    if gate is not None:
        return gate
    return render_template('bisect.html', summary=bc.summary())


@bp.route('/api/bisect/cases')
def api_cases():
    gate = _gate_json()
    if gate is not None:
        return gate
    return jsonify({'summary': bc.summary(), 'cases': bc.table()})


@bp.route('/api/bisect/case/<gene>')
def api_case(gene: str):
    gate = _gate_json()
    if gate is not None:
        return gate
    d = bc.detail(gene, request.args.get('cell_type'))
    return jsonify(d), (404 if 'error' in d else 200)
