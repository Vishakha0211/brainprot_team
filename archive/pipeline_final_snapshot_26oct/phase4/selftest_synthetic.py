#!/usr/bin/env python3
"""Synthetic end-to-end test of phase4_align_rescore.py (no MaSIF data needed).

Builds a bumpy 'target' surface with smooth fake descriptors, a binder that is
its exact complement (same points, opposite normals, descriptors = the target's
inverted descriptors + noise) moved by a hidden random rigid motion, and three
random decoy binders. Then runs Phase 4 and checks that
  (a) the true binder is ranked first, and
  (b) the recovered transform undoes the hidden motion (surface RMSD in A).
This tests the PLUMBING and the geometry code. It does NOT test how well the
pretrained CNN ranks real protein surfaces; that needs real MaSIF output.

usage: python selftest_synthetic.py <score_weights.npz> <workdir>
"""
import csv
import json
import os
import sys

import numpy as np
import open3d as o3d
from scipy.spatial import cKDTree

import phase4_align_rescore as p4

DIM = 16


def bumpy_sphere(n, radius, seed):
    rng = np.random.default_rng(seed)
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    th = np.pi * (1 + 5 ** 0.5) * i
    u = np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)
    k = rng.uniform(0.3, 0.9, (4, 3))
    ph = rng.uniform(0, 6.28, 4)
    bump = sum(np.sin(radius * u @ k[j] + ph[j]) for j in range(4)) * 1.2
    pts = u * (radius + bump[:, None])
    # analytic-ish normals via Open3D, oriented outward
    pc = o3d.geometry.PointCloud()
    pc.points = o3d.utility.Vector3dVector(pts)
    pc.estimate_normals(o3d.geometry.KDTreeSearchParamKNN(20))
    nrm = np.asarray(pc.normals)
    nrm[np.sum(nrm * pts, 1) < 0] *= -1
    return pts, nrm


def fake_desc(pts, nrm, seed):
    rng = np.random.default_rng(seed)
    W = rng.normal(0, 0.15, (3, DIM))
    V = rng.normal(0, 0.8, (3, DIM))
    return np.tanh(pts @ W) + 0.5 * (nrm @ V)


def patch_lists(pts, radius=12.0):
    tree = cKDTree(pts)
    return np.array([np.array(x, dtype=int) for x in tree.query_ball_point(pts, radius)],
                    dtype=object)


def write_ply(path, pts, nrm):
    pc = o3d.geometry.PointCloud()
    pc.points = o3d.utility.Vector3dVector(pts)
    pc.normals = o3d.utility.Vector3dVector(nrm)
    o3d.io.write_point_cloud(path, pc, write_ascii=True)


def rand_rigid(rng):
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    T = np.eye(4)
    T[:3, :3] = q
    T[:3, 3] = rng.uniform(-15, 15, 3)
    return T


def main(weights, work):
    os.makedirs(work, exist_ok=True)
    rng = np.random.default_rng(1)

    t_pts, t_nrm = bumpy_sphere(1500, 14.0, seed=10)
    t_desc_flipped = fake_desc(t_pts, t_nrm, seed=11)       # stands in for desc_flipped
    center = int(np.argmax(t_pts[:, 2]))                      # a vertex on top
    write_ply(f"{work}/target.ply", t_pts, t_nrm)
    np.save(f"{work}/target_desc_flipped.npy", t_desc_flipped)
    np.save(f"{work}/target_indices.npy", patch_lists(t_pts), allow_pickle=True)

    # TRUE binder: cap of the target within 22 A of the centre, normals reversed,
    # descriptors = target's inverted descriptors + noise, then hidden rigid motion.
    keep = np.where(np.linalg.norm(t_pts - t_pts[center], axis=1) < 22)[0]
    b_pts, b_nrm = t_pts[keep], -t_nrm[keep]
    b_desc = t_desc_flipped[keep] + rng.normal(0, 0.03, (len(keep), DIM))
    G = rand_rigid(rng)
    b_pts_m = b_pts @ G[:3, :3].T + G[:3, 3]
    b_nrm_m = b_nrm @ G[:3, :3].T

    binders = [("TRUE", b_pts_m, b_nrm_m, b_desc)]
    for i in range(3):                                          # decoys
        dp, dn = bumpy_sphere(900, 12.0 + 2 * i, seed=100 + i)
        binders.append((f"DECOY{i+1}", dp, dn, fake_desc(dp, dn, seed=200 + i)))

    with open(f"{work}/manifest.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["binder_id", "ply", "desc", "indices"])
        for bid, p, n, d in binders:
            write_ply(f"{work}/{bid}.ply", p, n)
            np.save(f"{work}/{bid}_desc.npy", d)
            np.save(f"{work}/{bid}_idx.npy", patch_lists(p), allow_pickle=True)
            w.writerow([bid, f"{bid}.ply", f"{bid}_desc.npy", f"{bid}_idx.npy"])

    top = p4.main(["--target-ply", f"{work}/target.ply",
                   "--target-desc", f"{work}/target_desc_flipped.npy",
                   "--target-indices", f"{work}/target_indices.npy",
                   "--manifest", f"{work}/manifest.csv",
                   "--score-weights", weights, "--out", f"{work}/out",
                   "--center-vertices", str(center), "--K", "40", "--top", "10"])

    best_true = next((r for r in top if r["binder_id"] == "TRUE"), None)
    print("\nranked binders:", [(r["binder_id"], round(r["nn_score"], 3)) for r in top[:6]])
    ok_rank = top[0]["binder_id"] == "TRUE"
    # undo-motion check: apply recovered T to moved binder points, compare with originals
    rmsd = float("nan")
    if best_true is not None:
        T = np.array(best_true["transformation"])
        back = b_pts_m @ T[:3, :3].T + T[:3, 3]
        rmsd = float(np.sqrt(np.mean(np.sum((back - b_pts) ** 2, axis=1))))
    print("true binder ranked first:", ok_rank)
    print("surface RMSD after recovered transform (A): %.3f" % rmsd)
    # NOTE: the recovered transform is for the patch around one binder vertex;
    # the cap lies in the same frame so the whole-cap RMSD is the fair check.
    return ok_rank, rmsd


if __name__ == "__main__":
    ok, rmsd = main(sys.argv[1], sys.argv[2])
    sys.exit(0 if (ok and rmsd < 2.0) else 1)
