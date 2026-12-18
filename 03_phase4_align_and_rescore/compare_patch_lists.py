#!/usr/bin/env python3
"""Compare our rebuilt 9 A patch lists with MaSIF's own p1_list_indices.npy.

For every surface point, reports whether the two lists match in order, whether
they hold the same points, and how much they overlap (shared / combined).
Also checks that MaSIF's point order matches the .ply file, since the lists
are meaningless otherwise. Also repeats the comparison for 12 A / 200 points.

usage: compare_patch_lists.py <export_dir> <output.csv>
"""
import csv, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import masif_surface as ms

prep = Path(sys.argv[1]) / "data_preparation"
rows = []
for folder, radius, cap in [("04a-precomputation_9A", 9.0, 100), ("04b-precomputation_12A", 12.0, 200)]:
    for d in sorted((prep / folder / "precomputation").iterdir()):
        surf = ms.read_masif_ply(str(prep / "01-benchmark_surfaces" / (d.name + ".ply")))
        v = surf["vertices"]
        xyz = np.stack([np.load(d / ("p1_%s.npy" % a)) for a in "XYZ"], axis=1)
        if xyz.shape != v.shape:
            sys.exit("%s: %s points vs %s in the .ply" % (d.name, xyz.shape, v.shape))
        real = np.load(d / "p1_list_indices.npy", allow_pickle=True, encoding="latin1")
        ours = ms.compute_patch_indices(v, surf["faces"], radius, cap)
        if len(real) != len(ours):
            sys.exit("%s: %d lists vs %d" % (d.name, len(real), len(ours)))
        order = same = size = 0
        overlap = []
        for a, b in zip(real, ours):
            a, b = [int(x) for x in a], [int(x) for x in b]
            order += a == b
            size += len(a) == len(b)
            sa, sb = set(a), set(b)
            same += sa == sb
            overlap.append(len(sa & sb) / len(sa | sb))
        n = len(real)
        rows.append({"radius": radius, "structure": d.name, "points": n,
                     "max_coord_diff": "%.2g" % np.abs(xyz - v).max(),
                     "identical_order": order, "same_members": same, "same_size": size,
                     "mean_overlap": "%.6f" % np.mean(overlap), "min_overlap": "%.4f" % min(overlap)})
        print(rows[-1], flush=True)
with open(sys.argv[2], "x", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
