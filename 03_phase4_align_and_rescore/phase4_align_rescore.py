#!/usr/bin/env python3
"""
Phase 4 -- structural alignment (RANSAC + ICP) and rescoring (1D CNN)
for ONE target peptide against a SHORTLIST of binders, using MaSIF output.

Adapted from masif-master/source/masif_ppi_search/second_stage_alignment_nn.py
and alignment_utils_masif_search.py (Gainza, Sverrisson et al., LPDI-EPFL,
Apache 2.0). What was kept the same as the original, and what was changed, is
listed in PHASE4_README.md. Short version:

  KEPT:    patch extraction (+0.25 A outward shift, target normals flipped),
           9 A / 100-point alignment patches (what the original's second stage
           reads), RANSAC settings (radius 1.0, 3 points, edge-length 0.9 /
           distance 1.5 / normal pi/2 checkers), point-to-plane ICP at 1.0 A,
           the three CNN input features (1/dist, 1/descriptor distance, normal
           dot product), 200-point cap, and the pretrained scoring network.
  CHANGED: one target instead of a benchmark loop; no ground truth needed;
           target centre vertex(es) are chosen by the user, taken from Phase 3's
           own best descriptor pairs, or farthest-point sampled (the original
           used shape-complementarity labels, which only exist for a bound PAIR
           of chains); Open3D >= 0.10 API support; CNN evaluated with plain
           numpy from converted weights (no TensorFlow needed at run time);
           ranked output with transforms, moved PDBs and a contact/clash count.

INPUT CONVENTIONS (what the Phase 2/3 pipeline must deliver):
  target_ply        MaSIF surface .ply (with normals)
  target_desc       descriptors of the TARGET, ALREADY INVERTED  ("..._desc_flipped.npy")
  target_indices    patch vertex lists, one entry per surface vertex.  MaSIF's
                    second stage reads these from the 9 A precomputation
                    (masif_opts["site"], radius 9.0, max 100 points), NOT from
                    the 12 A one used by the descriptor network.  Build them with
                    phase4_prepare_inputs.py / masif_surface.py.
  binder entries    ply, descriptors "..._desc_straight.npy" (NOT inverted),
                    patch index lists, and the chain PDB in the same frame as
                    the .ply, given in a manifest CSV.

Normally called through phase4_prepare_inputs.py, which builds the manifest and
the patch index lists from a Phase 2/3 export.  Run with --help for usage.
"""
import argparse
import copy
import csv
import json
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

import masif_surface as ms

# --------------------------------------------------------------------------
# Open3D compatibility layer (repo code targets open3d 0.5-0.9; modern is 0.10+)
# --------------------------------------------------------------------------
import open3d as o3d

_NEW_API = hasattr(o3d, "pipelines") and hasattr(o3d.pipelines, "registration")
reg = o3d.pipelines.registration if _NEW_API else o3d.registration


def make_feature(desc_matrix):
    """desc_matrix: (n_points, dim) -> Open3D Feature with data of shape (dim, n)."""
    f = reg.Feature()
    f.data = np.ascontiguousarray(desc_matrix.T)
    return f


def ransac_align(source, target, src_feat, tgt_feat, radius, iters, confidence):
    checkers = [
        reg.CorrespondenceCheckerBasedOnEdgeLength(0.9),
        reg.CorrespondenceCheckerBasedOnDistance(1.5),
        reg.CorrespondenceCheckerBasedOnNormal(np.pi / 2),
    ]
    est = reg.TransformationEstimationPointToPoint(False)
    if _NEW_API:
        # NOTE: new API has 'mutual_filter' and its 2nd criteria arg is a
        # confidence, not the old 'max_validation=500'. Assumption: 0.999.
        return reg.registration_ransac_based_on_feature_matching(
            source, target, src_feat, tgt_feat, False, radius, est, 3, checkers,
            reg.RANSACConvergenceCriteria(iters, confidence))
    return reg.registration_ransac_based_on_feature_matching(
        source, target, src_feat, tgt_feat, radius, est, 3, checkers,
        reg.RANSACConvergenceCriteria(iters, 500))


def icp_refine(source, target, init, max_dist=1.0):
    return reg.registration_icp(
        source, target, max_dist, init, reg.TransformationEstimationPointToPlane())


# --------------------------------------------------------------------------
# Pretrained 1D-CNN scorer (numpy re-implementation of score_nn.ScoreNN)
# --------------------------------------------------------------------------
class NumpyScoreNN:
    """6 x [Conv1D(k=1) -> BatchNorm -> ReLU] -> GlobalAvgPool ->
    Dense 128,64,32,16,8,4 (ReLU) -> Dense 2 (softmax). Inference only.
    Weights come from an .npz made by convert_score_weights.py.
    BatchNorm epsilon = 1e-3 (Keras default)."""

    EPS = 1e-3

    def __init__(self, npz_path):
        w = np.load(npz_path)
        self.conv = [(w[f"conv{i}_k"], w[f"conv{i}_b"]) for i in range(6)]
        self.bn = [tuple(w[f"bn{i}_{n}"] for n in
                         ("gamma", "beta", "mean", "var")) for i in range(6)]
        self.dense = [(w[f"dense{i}_k"], w[f"dense{i}_b"]) for i in range(7)]

    def eval(self, x):
        """x: (batch, 200, 3) -> (batch, 2) class probabilities."""
        h = x.astype(np.float64)
        for (k, b), (g, be, m, v) in zip(self.conv, self.bn):
            h = h @ k + b                       # kernel_size=1 conv == per-point dense
            h = g * (h - m) / np.sqrt(v + self.EPS) + be
            h = np.maximum(h, 0.0)
        h = h.mean(axis=1)                      # global average over all 200 rows
        for i, (k, b) in enumerate(self.dense):
            h = h @ k + b
            if i < len(self.dense) - 1:
                h = np.maximum(h, 0.0)
        h = h - h.max(axis=1, keepdims=True)
        e = np.exp(h)
        return e / e.sum(axis=1, keepdims=True)


def compute_nn_score(target_tree, target_patch, source_patch, tgt_descs, src_descs,
                     nn_model, rng, max_npoints=200):
    """Same three features as alignment_utils_masif_search.compute_nn_score.
    tgt_descs / src_descs are (n, dim) arrays aligned with the patch points."""
    src_pts = np.asarray(source_patch.points)
    npoints = src_pts.shape[0]
    nn_dists, nn_inds = target_tree.query(src_pts)
    desc_dists = np.linalg.norm(src_descs - tgt_descs[nn_inds], axis=1)
    desc_dists = np.maximum(desc_dists, 1e-6)   # original has no floor (1/0 -> inf)
    normal_dp = np.sum(np.asarray(source_patch.normals) *
                       np.asarray(target_patch.normals)[nn_inds], axis=1)
    nn_dists = np.maximum(nn_dists, 0.5)
    feats = np.stack([1.0 / nn_dists, 1.0 / desc_dists, normal_dp], axis=1)
    out = np.zeros((1, max_npoints, 3))
    if npoints > max_npoints:
        out[0] = feats[rng.choice(npoints, max_npoints, replace=False)]
    else:
        out[0, :npoints] = feats
    return float(nn_model.eval(out)[0, 1])


# --------------------------------------------------------------------------
# Patch helpers (same as get_patch_geo)
# --------------------------------------------------------------------------
def load_indices(path):
    arr = np.load(path, allow_pickle=True)
    return arr


def load_surface(path):
    """MaSIF .ply -> Open3D point cloud with normals, in file vertex order.

    Read with our own parser (masif_surface.read_masif_ply) rather than
    o3d.io.read_point_cloud: the MaSIF .ply carries extra per-vertex properties
    (charge, hbond, hphob, iface) between the coordinates and the normals, and
    the vertex order has to stay exactly as written because the descriptor rows
    and the patch index lists refer to it.
    """
    surf = ms.read_masif_ply(path)
    if surf["normals"] is None:
        sys.exit("%s has no normals -- is this a MaSIF surface file?" % path)
    pcd = o3d.geometry.PointCloud()
    pcd.points = o3d.utility.Vector3dVector(surf["vertices"])
    pcd.normals = o3d.utility.Vector3dVector(surf["normals"])
    return pcd


def read_pdb_heavy_atoms(path):
    """Heavy-atom coordinates (n,3) of a PDB file, hydrogens dropped."""
    pts = []
    with open(path) as f:
        for line in f:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            name = line[12:16].strip()
            if name.lstrip("0123456789").startswith("H"):
                continue
            pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.asarray(pts)


def contacts_and_clashes(target_atoms, binder_atoms, T,
                         contact_dist=4.5, clash_dist=2.0):
    """Heavy-atom contacts and clashes of a posed binder against the target.

    Reported, not used for ranking: the CNN score is the ranking signal, but a
    pose with no contacts (the patch aligned but the bodies apart) or with many
    clashes (the rest of the binder driven into the peptide) is not a usable
    starting point for Phase 5.
    """
    moved = binder_atoms @ np.asarray(T)[:3, :3].T + np.asarray(T)[:3, 3]
    tree = cKDTree(target_atoms)
    d, _ = tree.query(moved)
    return int(np.sum(d <= contact_dist)), int(np.sum(d < clash_dist))


def get_patch(pcd, indices, center, descs, outward_shift=0.25, flip=False):
    idx = np.asarray(indices[center], dtype=int)
    pts = np.asarray(pcd.points)[idx]
    nrm = np.asarray(pcd.normals)[idx]
    pts = pts + outward_shift * nrm
    if flip:
        nrm = -nrm
    patch = o3d.geometry.PointCloud()
    patch.points = o3d.utility.Vector3dVector(pts)
    patch.normals = o3d.utility.Vector3dVector(nrm)
    return patch, descs[idx, :]


def farthest_point_centers(points, n, seed=0):
    rng = np.random.default_rng(seed)
    pts = np.asarray(points)
    chosen = [int(rng.integers(len(pts)))]
    d = np.linalg.norm(pts - pts[chosen[0]], axis=1)
    while len(chosen) < min(n, len(pts)):
        nxt = int(np.argmax(d))
        chosen.append(nxt)
        d = np.minimum(d, np.linalg.norm(pts - pts[nxt], axis=1))
    return chosen


# --------------------------------------------------------------------------
# PDB transform (move a binder PDB into the target frame)
# --------------------------------------------------------------------------
def transform_pdb(src, dst, T):
    R, t = T[:3, :3], T[:3, 3]
    with open(src) as fi, open(dst, "w") as fo:
        for line in fi:
            if line.startswith(("ATOM", "HETATM")):
                x = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                y = R @ x + t
                line = line[:30] + "%8.3f%8.3f%8.3f" % tuple(y) + line[54:]
            fo.write(line)


# --------------------------------------------------------------------------
# Main protocol
# --------------------------------------------------------------------------
def read_manifest(path):
    """CSV with header: binder_id,ply,desc,indices[,pdb]  (paths may be relative
    to the manifest file)."""
    base = os.path.dirname(os.path.abspath(path))
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            for k in ("ply", "desc", "indices", "pdb"):
                if r.get(k):
                    r[k] = r[k] if os.path.isabs(r[k]) else os.path.join(base, r[k])
            rows.append(r)
    return rows


def descriptor_shortlist(target_desc, centers, binders, K):
    """Stage 1, kept from the original: for a target centre, rank every vertex of
    every binder by the Euclidean distance between its straight descriptor and
    the inverted target descriptor at that centre, and keep the best K.

    The original has exactly one target centre and takes the best K over the
    whole library (`ranking = np.argsort(all_desc_dists); chosen_top =
    ranking[0:K]`).  With several centres that is done once per centre, so each
    centre gets its own K candidates: a centre is a hypothesis about where the
    binding happens, and one centre with very close matches should not crowd the
    others out of the alignment stage.
    """
    cand = []
    for c in centers:
        dists, ids, vixs = [], [], []
        for b in binders:
            d = np.linalg.norm(b["desc_arr"] - target_desc[c], axis=1)
            dists.append(d)
            ids.append(np.full(len(d), b["binder_id"], dtype=object))
            vixs.append(np.arange(len(d)))
        dists = np.concatenate(dists)
        ids = np.concatenate(ids)
        vixs = np.concatenate(vixs)
        for j in np.argsort(dists)[:K]:
            cand.append((float(dists[j]), c, str(ids[j]), int(vixs[j])))
    cand.sort()
    return cand


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--target-ply", required=True)
    ap.add_argument("--target-desc", required=True, help="INVERTED target descriptors (.npy, n x dim)")
    ap.add_argument("--target-indices", required=True, help="p1_list_indices.npy")
    ap.add_argument("--manifest", required=True, help="binder manifest CSV")
    ap.add_argument("--score-weights", required=True, help="score_nn_weights.npz")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--target-pdb", default=None,
                    help="target chain PDB in the same frame as the .ply; "
                         "enables the contact/clash count per pose")
    ap.add_argument("--center-vertices", type=int, nargs="*", default=None,
                    help="target patch centre vertex index(es)")
    ap.add_argument("--centers-file", default=None,
                    help="file with one target centre vertex per line "
                         "(written by phase4_prepare_inputs.py)")
    ap.add_argument("--auto-centers", type=int, default=10,
                    help="if no centres given, use N farthest-point-sampled vertices")
    ap.add_argument("--K", type=int, default=100,
                    help="descriptor-matched candidates per target centre to align")
    ap.add_argument("--ransac-iter", type=int, default=2000)
    ap.add_argument("--ransac-radius", type=float, default=1.0)
    ap.add_argument("--confidence", type=float, default=0.999)
    ap.add_argument("--top", type=int, default=50,
                    help="how many placements to keep in the CSV and the "
                         "transforms JSON (use a large number to keep them all, "
                         "e.g. for the positive control)")
    ap.add_argument("--write-poses", type=int, default=20,
                    help="how many of those to also write out as moved PDBs")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)

    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    np.random.seed(a.seed)
    if hasattr(o3d, "utility") and hasattr(o3d.utility, "random"):
        o3d.utility.random.seed(a.seed)

    nn_model = NumpyScoreNN(a.score_weights)

    target_pcd = load_surface(a.target_ply)
    target_desc = np.load(a.target_desc)
    target_idx = load_indices(a.target_indices)
    if target_desc.shape[0] != len(target_pcd.points):
        sys.exit("target descriptors (%d) and ply vertices (%d) differ"
                 % (target_desc.shape[0], len(target_pcd.points)))

    target_idx_sizes = np.array([len(x) for x in target_idx])
    print("target: %d vertices, patches of %d-%d points"
          % (len(target_pcd.points), target_idx_sizes.min(), target_idx_sizes.max()))

    binders = []
    for r in read_manifest(a.manifest):
        pcd = load_surface(r["ply"])
        d = np.load(r["desc"])
        if d.shape[0] != len(pcd.points):
            sys.exit("binder %s: descriptors (%d) and ply vertices (%d) differ"
                     % (r["binder_id"], d.shape[0], len(pcd.points)))
        if d.shape[1] != target_desc.shape[1]:
            sys.exit("binder %s: descriptor dimension %d != target %d"
                     % (r["binder_id"], d.shape[1], target_desc.shape[1]))
        idx = load_indices(r["indices"])
        if len(idx) != len(pcd.points):
            sys.exit("binder %s: %d patch index lists but %d ply vertices"
                     % (r["binder_id"], len(idx), len(pcd.points)))
        binders.append(dict(binder_id=r["binder_id"], pcd=pcd, desc_arr=d,
                            idx=idx, pdb=r.get("pdb")))
    by_id = {b["binder_id"]: b for b in binders}
    print("binders: %d" % len(binders))

    if a.centers_file:
        with open(a.centers_file) as f:
            centers = [int(line) for line in f if line.strip()]
    elif a.center_vertices:
        centers = list(a.center_vertices)
    else:
        centers = farthest_point_centers(np.asarray(target_pcd.points),
                                         a.auto_centers, a.seed)
        print("no centres given: farthest-point sampling %d vertices"
              % a.auto_centers)
    if len(target_idx) != len(target_pcd.points):
        sys.exit("target: %d patch index lists but %d ply vertices"
                 % (len(target_idx), len(target_pcd.points)))
    print("target centres:", centers)

    target_atoms = None
    if a.target_pdb:
        target_atoms = read_pdb_heavy_atoms(a.target_pdb)
        print("target PDB: %d heavy atoms (contacts/clashes will be counted)"
              % len(target_atoms))

    shortlist = descriptor_shortlist(target_desc, centers, binders, a.K)
    print("aligning %d candidate patches ..." % len(shortlist))

    results = []
    cache_target = {}
    for done, (desc_dist, c, bid, v) in enumerate(shortlist, 1):
        if done % 200 == 0 or done == len(shortlist):
            sys.stdout.write("\r  aligned %d/%d" % (done, len(shortlist)))
            sys.stdout.flush()
        if c not in cache_target:
            tp, td = get_patch(target_pcd, target_idx, c, target_desc, flip=True)
            cache_target[c] = (tp, td, cKDTree(np.asarray(tp.points)))
        tpatch, tdesc, ttree = cache_target[c]
        b = by_id[bid]
        spatch, sdesc = get_patch(b["pcd"], b["idx"], v, b["desc_arr"])
        rr = ransac_align(spatch, tpatch, make_feature(sdesc), make_feature(tdesc),
                          a.ransac_radius, a.ransac_iter, a.confidence)
        ransac_fit, ransac_rmse = rr.fitness, rr.inlier_rmse
        icp = icp_refine(spatch, tpatch, rr.transformation)
        spatch.transform(icp.transformation)
        score = compute_nn_score(ttree, tpatch, spatch, tdesc, sdesc, nn_model, rng)
        results.append(dict(binder_id=bid, binder_vertex=v, target_center=c,
                            desc_dist=desc_dist, nn_score=score,
                            ransac_fitness=ransac_fit, ransac_rmse=ransac_rmse,
                            icp_fitness=icp.fitness, icp_rmse=icp.inlier_rmse,
                            transformation=np.asarray(icp.transformation).tolist()))

    print()
    results.sort(key=lambda r: -r["nn_score"])
    top = results[:a.top]

    # Contacts and clashes of the top poses (reported, not used for ranking).
    atom_cache = {}
    for r in top:
        r["n_contacts"] = ""
        r["n_clashes"] = ""
        pdb = by_id[r["binder_id"]].get("pdb")
        if target_atoms is not None and pdb:
            if r["binder_id"] not in atom_cache:
                atom_cache[r["binder_id"]] = read_pdb_heavy_atoms(pdb)
            n_c, n_x = contacts_and_clashes(
                target_atoms, atom_cache[r["binder_id"]], np.array(r["transformation"]))
            r["n_contacts"], r["n_clashes"] = n_c, n_x

    with open(os.path.join(a.out, "phase4_ranked.csv"), "w", newline="") as f:
        cols = ["rank", "binder_id", "binder_vertex", "target_center", "nn_score",
                "desc_dist", "ransac_fitness", "ransac_rmse", "icp_fitness", "icp_rmse",
                "n_contacts", "n_clashes"]
        w = csv.writer(f)
        w.writerow(cols)
        for i, r in enumerate(top, 1):
            w.writerow([i] + [r[k] for k in cols[1:]])
    with open(os.path.join(a.out, "phase4_transforms.json"), "w") as f:
        json.dump([{**{k: r[k] for k in ("binder_id", "binder_vertex", "target_center", "nn_score")},
                    "rank": i, "transformation_binder_to_target": r["transformation"]}
                   for i, r in enumerate(top, 1)], f, indent=1)
    posedir = os.path.join(a.out, "poses")
    os.makedirs(posedir, exist_ok=True)
    for i, r in enumerate(top[:a.write_poses], 1):
        pdb = by_id[r["binder_id"]].get("pdb")
        if pdb:
            transform_pdb(pdb, os.path.join(posedir, "rank%03d_%s.pdb" % (i, r["binder_id"])),
                          np.array(r["transformation"]))
    print("wrote %s (%d ranked)" % (a.out, len(top)))
    print("\nrank binder                  score  desc_dist  icp_fit  contacts clashes")
    for i, r in enumerate(top[:15], 1):
        print("%4d %-22s %6.3f  %9.3f  %7.3f  %8s %7s"
              % (i, r["binder_id"], r["nn_score"], r["desc_dist"],
                 r["icp_fitness"], r["n_contacts"], r["n_clashes"]))
    best = {}
    for r in results:
        if r["nn_score"] > best.get(r["binder_id"], -1):
            best[r["binder_id"]] = r["nn_score"]
    print("\nbest score per binder:")
    for bid, s in sorted(best.items(), key=lambda kv: -kv[1]):
        print("  %-22s %6.3f" % (bid, s))
    return top


if __name__ == "__main__":
    main()
