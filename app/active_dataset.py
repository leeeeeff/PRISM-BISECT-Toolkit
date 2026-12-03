"""Session-scoped "active dataset" — one dataset (a demo tissue, or the user's own upload) shared
across My Data / Analysis Hub / Individual / BISECT. Set only from My Data (mydata.py); read by
every other blueprint to decide what to render.

{'kind': 'demo', 'tissue': 'brain_672' | 'muscle'}   — one of mydata.py's TISSUE_OPTIONS
{'kind': 'uploaded', 'job_id': '<uuid>'}             — a job under data/uploads/ (raw pipeline or
                                                        processed-zip path, both land here the same way)
None                                                  — nothing selected yet
"""
from flask import session

_KEY = 'active_dataset'

# Individual/BISECT/Analysis Hub deep-dive views are brain-universe-only infrastructure today
# (config.DEFAULT_UNIVERSE='brain', prism_app_flask/data/isoform_index/ has no muscle/ or uploaded
# universe) — muscle-demo and uploaded datasets get an honest "not built yet" gate there instead of
# a silently-wrong render.
_DEEP_VIEW_TISSUES = ('brain_672', 'brain')


def get_active():
    return session.get(_KEY)


def set_demo(tissue: str):
    session[_KEY] = {'kind': 'demo', 'tissue': tissue}


def set_uploaded(job_id: str):
    session[_KEY] = {'kind': 'uploaded', 'job_id': job_id}


def clear():
    session.pop(_KEY, None)


def supports_deep_view(active) -> bool:
    return bool(active) and active.get('kind') == 'demo' and active.get('tissue') in _DEEP_VIEW_TISSUES
