#!/usr/bin/env python3
"""One-off: convert MaSIF's pretrained scoring-network checkpoint
(transformation_training_data/models/nn_score/trained_model.hdf5.*, a TensorFlow
object-based checkpoint despite the name) into a plain .npz that
phase4_align_rescore.py reads with numpy only.

Needs TensorFlow (any 2.x) ONLY for this conversion step.

usage: python convert_score_weights.py <checkpoint_prefix> <out.npz>
   e.g. python convert_score_weights.py .../nn_score/trained_model.hdf5 score_nn_weights.npz
"""
import re
import sys

import numpy as np
import tensorflow as tf


def main(prefix, out):
    reader = tf.train.load_checkpoint(prefix)
    names = sorted(reader.get_variable_to_shape_map())
    layers = {}
    for n in names:
        m = re.match(r"layer-(\d+)/(\w+)/\.ATTRIBUTES/VARIABLE_VALUE$", n)
        if m:
            layers.setdefault(int(m.group(1)), {})[m.group(2)] = reader.get_tensor(n)
    if not layers:
        sys.exit("no layer-N weight variables found; variables were:\n" + "\n".join(names))
    # Expected order: 6 x (Conv1D, BatchNorm) interleaved, then 7 Dense layers.
    order = sorted(layers)
    if len(order) != 6 + 6 + 7:
        sys.exit("expected 19 weighted layers, found %d: %s" % (len(order), order))
    save = {}
    for i in range(6):
        conv, bn = layers[order[2 * i]], layers[order[2 * i + 1]]
        k = conv["kernel"]                       # (1, in, out) for Conv1D k=1
        save[f"conv{i}_k"] = k.reshape(k.shape[-2], k.shape[-1])
        save[f"conv{i}_b"] = conv["bias"]
        save[f"bn{i}_gamma"], save[f"bn{i}_beta"] = bn["gamma"], bn["beta"]
        save[f"bn{i}_mean"], save[f"bn{i}_var"] = bn["moving_mean"], bn["moving_variance"]
    for j in range(7):
        d = layers[order[12 + j]]
        save[f"dense{j}_k"], save[f"dense{j}_b"] = d["kernel"], d["bias"]
    np.savez(out, **save)
    print("saved", out, {k: v.shape for k, v in save.items()})


if __name__ == "__main__":
    main(*sys.argv[1:3])
