#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
compute_esm2_all_layers_generic.py
====================================
Argparse-parameterized version of compute_esm2_all_layers.py for an arbitrary isoform population —
the original hardcodes PEP_FILE/ISO_LIST to the fixed 36,748-isoform muscle-train population (no
CLI args for them at all, unlike its sibling compute_esm2_embeddings.py). Reuses the exact
parse_pep_file/compute_all_layers_batch logic (imported, not duplicated).

출력:
  <out_dir>/esm2_layer_NN_t30_150M.npy  (NN=01..30)  shape: (n_isoform, 640)  float32

실행:
  python compute_esm2_all_layers_generic.py --pep_file your.pep --iso_list iso_ids.npy \
    --out_dir layer_embeddings/ [--batch_size 32] [--gpu 0]
"""
import argparse
import os
import time
from datetime import datetime

import numpy as np
import torch

from compute_esm2_all_layers import compute_all_layers_batch, parse_pep_file

MODEL_TAG = 'esm2_t30_150M_UR50D'
N_LAYERS = 30


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pep_file', required=True)
    p.add_argument('--iso_list', required=True)
    p.add_argument('--out_dir', required=True)
    p.add_argument('--batch_size', type=int, default=32)
    p.add_argument('--max_len', type=int, default=1022)
    p.add_argument('--gpu', type=int, default=0)
    return p.parse_args()


def main():
    args = parse_args()
    device = torch.device(f'cuda:{args.gpu}' if torch.cuda.is_available() else 'cpu')
    print(f"[{datetime.now():%H:%M:%S}] Device: {device}")

    def out_path(l):
        return os.path.join(args.out_dir, f'esm2_layer_{l:02d}_t30_150M.npy')

    todo = list(range(1, N_LAYERS + 1))

    iso_arr = np.load(args.iso_list, allow_pickle=True)
    iso_list = [s.decode() if isinstance(s, bytes) else str(s) for s in iso_arr]
    N = len(iso_list)
    print(f"  Isoforms: {N}")

    print(f"[{datetime.now():%H:%M:%S}] Parsing {args.pep_file}")
    pep_seqs = parse_pep_file(args.pep_file, max_len=args.max_len)
    seqs_ordered = [pep_seqs.get(iso_id, None) for iso_id in iso_list]
    valid_indices = [(i, iso_list[i], seqs_ordered[i]) for i in range(N) if seqs_ordered[i] is not None]
    n_missing = N - len(valid_indices)
    print(f"  Coverage: {len(valid_indices)}/{N}  missing={n_missing}")

    print(f"[{datetime.now():%H:%M:%S}] Loading {MODEL_TAG}")
    import esm
    loader = getattr(esm.pretrained, MODEL_TAG)
    model, alphabet = loader()
    model = model.eval().to(device)
    batch_converter = alphabet.get_batch_converter()
    assert model.num_layers == N_LAYERS, f"Expected {N_LAYERS} layers, got {model.num_layers}"
    print(f"  num_layers={model.num_layers}  embed_dim={model.embed_dim}")

    D = model.embed_dim
    layer_matrices = {l: np.zeros((N, D), dtype=np.float32) for l in todo}

    bs = args.batch_size
    n_valid = len(valid_indices)
    n_batches = (n_valid + bs - 1) // bs
    t0 = time.time()

    print(f"\n[{datetime.now():%H:%M:%S}] Starting inference ({n_batches} batches, bs={bs})")
    for b_idx in range(n_batches):
        b_start = b_idx * bs
        b_end = min(b_start + bs, n_valid)
        batch = valid_indices[b_start:b_end]
        indices = [x[0] for x in batch]
        labels = [x[1] for x in batch]
        aa_seqs = [x[2] for x in batch]
        seqs = list(zip(labels, aa_seqs))

        try:
            layer_embs = compute_all_layers_batch(model, batch_converter, seqs, device, N_LAYERS)
        except RuntimeError as e:
            if 'out of memory' in str(e).lower():
                torch.cuda.empty_cache()
                print(f"\n  [OOM] Batch {b_idx}: splitting to half-batches")
                half = max(1, bs // 2)
                layer_embs = {l: np.zeros((len(batch), D), dtype=np.float32) for l in range(1, N_LAYERS + 1)}
                for sub_start in range(0, len(batch), half):
                    sub = batch[sub_start:sub_start + half]
                    sub_seqs = list(zip([x[1] for x in sub], [x[2] for x in sub]))
                    sub_embs = compute_all_layers_batch(model, batch_converter, sub_seqs, device, N_LAYERS)
                    for l in range(1, N_LAYERS + 1):
                        layer_embs[l][sub_start:sub_start + len(sub)] = sub_embs[l]
            else:
                raise

        for l in todo:
            for k, idx in enumerate(indices):
                layer_matrices[l][idx] = layer_embs[l][k]

        if (b_idx + 1) % 20 == 0 or b_idx == n_batches - 1:
            elapsed = time.time() - t0
            print(f"  [{b_idx+1:4d}/{n_batches}] {b_end}/{n_valid}  elapsed={elapsed:.0f}s")

    print(f"\n[{datetime.now():%H:%M:%S}] Saving {len(todo)} layer files...")
    os.makedirs(args.out_dir, exist_ok=True)
    for l in todo:
        path = out_path(l)
        np.save(path, layer_matrices[l])

    total = time.time() - t0
    print(f"\n[{datetime.now():%H:%M:%S}] Done. {total:.0f}s ({total/60:.1f} min)")


if __name__ == '__main__':
    main()
