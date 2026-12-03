# -*- coding: utf-8 -*-
"""
score_new_isoforms.py
======================
Zero-shot PRISM GO scoring for a NEW isoform population, reproducing production
(v15d_bp_clean.py)'s exact architecture: pooled-L30 ESM-2 embedding -> 5-seed MLP ensemble
(Dense 256->128->64->1, BatchNorm+Dropout, BinaryFocalCrossentropy gamma=2.0) trained fresh on
muscle-train labels, predicted zero-shot on the new embeddings. Same 18 BP-only GO terms and the
same muscle-train label source (human_annotations_unified_bp.txt).

v15d_bp_clean.py's functions (build_v10b/run_ensemble/load_labels) close over module-level globals
set by loading the FIXED muscle-train+test data, so they aren't directly importable for a new
population — this script duplicates that exact same architecture rather than reusing the closures
(the underlying training code IS identical; only which arrays it is pointed at differs). This is
the honest zero-shot pattern already used to produce this project's brain scores (see
v20b_brain_port.py) — there is no frozen/saved PRISM checkpoint anywhere in this codebase, so
"scoring new data" always means retraining this small head, not loading weights.

실행:
  python score_new_isoforms.py --embeddings X_new_L30_pooled.npy --iso-ids iso_ids.npy \
    --out score_matrix.npy [--go-subset GO:0007204,GO:0006096]  # optional, for fast verification
"""
import argparse
import json
import os
import warnings

warnings.filterwarnings('ignore')
os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.environ['TF_GPU_ALLOCATOR'] = 'cuda_malloc_async'

import numpy as np  # noqa: E402
import tensorflow as tf  # noqa: E402
from sklearn.metrics import average_precision_score  # noqa: E402
from tensorflow.keras import callbacks, layers, models  # noqa: E402

tf.get_logger().setLevel('ERROR')
gpus = tf.config.list_physical_devices('GPU')
if gpus:
    try:
        for g in gpus:
            tf.config.experimental.set_memory_growth(g, True)
        tf.config.set_visible_devices(gpus[0], 'GPU')
    except Exception:
        pass

DATA_DIR = '../data'
ANNOT_DIR = '../data/raw_data/data/annotations'
ID_DIR = '../data/raw_data/data/id_lists'
N_SEEDS = 5

GO_TERMS = {
    'GO:0007204': 'Ca2+ signaling', 'GO:0045214': 'Sarcomere organization',
    'GO:0006941': 'Muscle contraction', 'GO:0006914': 'Autophagy',
    'GO:0043161': 'Proteasome-UPS', 'GO:0007519': 'Skeletal muscle dev',
    'GO:0042692': 'Muscle cell diff', 'GO:0055074': 'Ca2+ homeostasis',
    'GO:0007005': 'Mitochondrion org', 'GO:0007517': 'Muscle organ dev',
    'GO:0032006': 'TOR signaling', 'GO:0030048': 'Actin-based movement',
    'GO:0006096': 'Glycolysis', 'GO:0007268': 'Synaptic transmission',
    'GO:0007018': 'MT-based movement', 'GO:0031175': 'Neuron proj development',
    'GO:0030182': 'Neuron diff', 'GO:0000226': 'MT cytoskeleton org',
}


def load_ids(p):
    arr = np.load(p, allow_pickle=True)
    return [x.decode() if isinstance(x, bytes) else str(x) for x in arr]


def build_v10b():
    inp = layers.Input(shape=(640,))
    x = layers.Dense(256, activation='relu')(inp)
    x = layers.BatchNormalization()(x)
    x = layers.Dropout(0.3)(x)
    x = layers.Dense(128, activation='relu')(x)
    x = layers.Dropout(0.2)(x)
    x = layers.Dense(64, activation='relu')(x)
    out = layers.Dense(1, activation='sigmoid')(x)
    return models.Model(inputs=inp, outputs=out)


def run_ensemble(X_tr, y_tr, X_te):
    seed_preds = []
    for s in range(N_SEEDS):
        tf.random.set_seed(s * 137 + 42)
        np.random.seed(s * 137 + 42)
        idx = np.random.permutation(len(X_tr))
        m = build_v10b()
        m.compile(optimizer=tf.keras.optimizers.Adam(1e-3),
                  loss=tf.keras.losses.BinaryFocalCrossentropy(gamma=2.0))
        cb = [callbacks.EarlyStopping(monitor='val_loss', patience=10,
                                      restore_best_weights=True, verbose=0),
              callbacks.ReduceLROnPlateau(patience=5, factor=0.5, verbose=0)]
        m.fit(X_tr[idx], y_tr[idx], epochs=80, batch_size=512,
              validation_split=0.1, callbacks=cb, verbose=0)
        seed_preds.append(m.predict(X_te, batch_size=1024, verbose=0).flatten())
    return np.mean(seed_preds, axis=0)


def load_labels(go_term, tr_sym, namespace='BP'):
    pos = set()
    annotation_path = f'{ANNOT_DIR}/human_annotations_unified_{namespace.lower()}.txt'
    with open(annotation_path) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) > 1 and go_term in parts[1:]:
                pos.add(parts[0])
    return np.array([1 if s in pos else 0 for s in tr_sym], dtype=np.float32)


GO_SET_CATALOG = '../data/validated_go_sets.json'


def load_go_set(name):
    """Named set from the validated-GO-set catalog (hMuscle/data/validated_go_sets.json) —
    go_ids -> {name} dict, insertion order preserved (score_matrix column order == go_ids order)."""
    catalog = json.loads(open(GO_SET_CATALOG).read())
    sets = catalog['sets']
    if name not in sets:
        raise SystemExit(f"unknown --go-set {name!r}. Available: {list(sets)}")
    entry = sets[name]
    terms = {go_id: entry['go_names'][go_id] for go_id in entry['go_ids']}
    return terms, entry.get('namespace', 'BP').upper()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--embeddings', required=True, help='(N, 640) pooled-L30 ESM-2 embeddings, new isoforms')
    ap.add_argument('--iso-ids', required=True, help='.npy isoform ids, row-aligned with --embeddings')
    ap.add_argument('--out', required=True, help='output score_matrix.npy path')
    ap.add_argument('--go-subset', default=None,
                     help='comma-separated GO ids to restrict to (applied after --go-set, default: all 18)')
    ap.add_argument('--go-set', default=None,
                     help=f'named set from {GO_SET_CATALOG} (default: hardcoded 18-term production '
                          f'GO_TERMS in this file, same as --go-set muscle_18_flagship)')
    args = ap.parse_args()

    if args.go_set:
        go_terms, namespace = load_go_set(args.go_set)
    else:
        go_terms, namespace = GO_TERMS, 'BP'
    if args.go_subset:
        keep = set(args.go_subset.split(','))
        go_terms = {k: v for k, v in go_terms.items() if k in keep}
        print(f"[subset] scoring {len(go_terms)} terms "
              f"GO terms: {list(go_terms)}")

    print('[1/3] loading muscle-train (production label source, unchanged for any new population)...')
    X_tr = np.load(f'{DATA_DIR}/esm2_train_human_t30_150M.npy').astype(np.float32)
    tr_geneid = load_ids(f'{ID_DIR}/train_gene_list.npy')
    ENSG2SYM = {}
    with open(f'{ID_DIR}/ensembl_to_symbol.txt') as f:
        next(f)
        for line in f:
            p = line.strip().split()
            if len(p) >= 5:
                ENSG2SYM[p[0]] = p[4]
    tr_sym = [ENSG2SYM.get(g.split('.')[0], g.split('.')[0]) for g in tr_geneid]
    print(f'  X_tr {X_tr.shape}')

    print('[2/3] loading new isoform population...')
    X_new = np.load(args.embeddings).astype(np.float32)
    iso_ids = load_ids(args.iso_ids)
    assert X_new.shape[0] == len(iso_ids), 'embeddings/iso-ids row count mismatch'
    assert X_new.shape[1] == 640, f'expected 640-dim pooled embeddings, got {X_new.shape[1]}'
    print(f'  X_new {X_new.shape}')

    print(f'\n[3/3] scoring ({X_new.shape[0]} isoforms x {len(go_terms)} GO terms)...')
    score_matrix = np.zeros((X_new.shape[0], len(go_terms)), dtype=np.float32)
    auprc_row = {}
    for gi, (go_term, go_name) in enumerate(go_terms.items()):
        y_tr = load_labels(go_term, tr_sym, namespace=namespace)
        if y_tr.sum() < 5:
            print(f'  [{gi+1}/{len(go_terms)}] {go_term} {go_name:22s}  SKIP (train_pos={int(y_tr.sum())})')
            continue
        preds = run_ensemble(X_tr, y_tr, X_new)
        score_matrix[:, gi] = preds
        print(f'  [{gi+1}/{len(go_terms)}] {go_term} {go_name:22s}  '
              f'train_pos={int(y_tr.sum())}  pred_mean={preds.mean():.4f}  pred_std={preds.std():.4f}')

    np.save(args.out, score_matrix)
    with open(str(args.out).rsplit('.', 1)[0] + '_meta.json', 'w') as f:
        json.dump({'go_terms': go_terms, 'n_isoforms': X_new.shape[0],
                    'go_set': args.go_set or 'muscle_18_flagship',
                    'namespace': namespace,
                    'annotation_source': f'human_annotations_unified_{namespace.lower()}.txt'}, f, indent=2)
    print(f'\n[Save] {args.out}  shape={score_matrix.shape}')


if __name__ == '__main__':
    main()
