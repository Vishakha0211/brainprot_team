#!/usr/bin/env python3
"""Ask Phase 4 the one question a ranking cannot answer: what score does the
CORRECT placement get?

If the known binder ranks badly, there are two very different reasons:

  (a) the right placement was never built -- the shortlisting or the choice of
      target centre missed the true interface patch; or
  (b) the right placement was built (or can be built) and the pretrained scorer
      simply does not like it.

(a) is something to fix in the protocol, (b) is a limit of the method on this
kind of target.  This script separates them, using the crystal complex in the
Phase 2/3 export as the answer key:

  1. superpose the crystal peptide on the predicted peptide, as in
     phase4_positive_control.py, to get the crystal frame into Phase 4's frame;
  2. superpose the binder MODEL (the AlphaFold scaffold whose surface Phase 4
     uses) on the crystal binder chain in that frame.  The result, T_true, is
     where Phase 4 would have to put the binder to be right;
  3. find the true interface patches: target vertices and binder vertices that
     face each other once T_true is applied;
  4. report, for those patches:
       - the descriptor distance, and its rank among ALL (target centre, binder
         vertex) pairs -- i.e. whether stage 1 would ever shortlist them;
       - the CNN score of the exact crystal-derived placement (T_true, no
         fitting at all);
       - the CNN score and RMSD after the usual RANSAC + ICP started from those
         patches.

usage:
  python phase4_probe_true_site.py --export-dir <export> [--binder MDM2Q00987_A]
"""
import argparse
import csv
import json
import os
import sys

import numpy as np
from scipy.spatial import cKDTree
import open3d as o3d

import masif_surface as ms
import phase4_align_rescore as p4
import phase4_positive_control as pc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--export-dir", required=True)
    ap.add_argument("--binder", default=None, help="binder_id of the known binder")
    ap.add_argument("--score-weights", default="score_nn_weights.npz")
    ap.add_argument("--reference", default=None)
    ap.add_argument("--target-chain", default=None)
    ap.add_argument("--face-cutoff", type=float, default=4.0,
                    help="a surface vertex counts as interface if it comes within "
                         "this many A of the other surface in the true placement")
    ap.add_argument("--n-probe", type=int, default=25,
                    help="how many true interface patch pairs to align")
    ap.add_argument("--ransac-iter", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)

    export = os.path.abspath(a.export_dir)
    work = os.path.join(export, "phase4_inputs")
    prep = json.load(open(os.path.join(work, "prepare_report.json")))
    target_id = prep["target"]["structure_id"]
    target_pdb = prep["target"]["pdb"]
    out_dir = a.out or os.path.join(export, "phase4_probe_true_site")
    os.makedirs(out_dir, exist_ok=True)

    ref = a.reference
    if ref is None:
        refdir = os.path.join(export, "reference")
        files = [f for f in sorted(os.listdir(refdir)) if f.lower().endswith(".pdb")]
        if len(files) != 1:
            sys.exit("give --reference")
        ref = os.path.join(refdir, files[0])

    with open(os.path.join(work, "binders.csv"), newline="") as f:
        manifest = {r["binder_id"]: r for r in csv.DictReader(f)}

    def resolve(binder_id, key):
        p = manifest[binder_id][key]
        return p if os.path.isabs(p) else os.path.join(work, p)

    crystal = pc.read_ca(ref)
    predicted = pc.read_ca(target_pdb)
    pred_chain = next(iter(predicted))
    target_chain = a.target_chain or min(crystal, key=lambda c: len(crystal[c]))
    binder_chain = [c for c in crystal if c != target_chain]
    if len(binder_chain) != 1:
        sys.exit("crystal file has chains %r" % sorted(crystal))
    binder_chain = binder_chain[0]

    if a.binder is None:
        probe = pc.sequence_of(crystal[binder_chain])[:20]
        hits = [bid for bid in manifest
                if any(probe in pc.sequence_of(ch)
                       for ch in pc.read_ca(resolve(bid, "pdb")).values())]
        if len(hits) != 1:
            sys.exit("give --binder (candidates: %r)" % hits)
        a.binder = hits[0]

    print("PROBING THE TRUE BINDING SITE")
    print("=" * 70)
    print("target %s, known binder %s, crystal %s"
          % (target_id, a.binder, os.path.basename(ref)))

    # --- 1. crystal frame -> Phase 4 frame --------------------------------
    pairs, how = pc.align_by_sequence(crystal[target_chain], predicted[pred_chain])
    T_ref, pep_rmsd = pc.kabsch(
        np.array([crystal[target_chain][i][2] for i, _ in pairs]),
        np.array([predicted[pred_chain][j][2] for _, j in pairs]))
    print("\npeptide superposition: %s, CA RMSD %.2f A" % (how, pep_rmsd))

    # --- 2. where the binder model has to go ------------------------------
    model_ca = pc.read_ca(resolve(a.binder, "pdb"))
    model_res = next(iter(model_ca.values()))
    matched, mismatched = pc.match_by_number(crystal[binder_chain], model_res)
    if mismatched:
        print("WARNING: %d residues disagree in name between crystal and model"
              % len(mismatched))
    if len(matched) < 10:
        sys.exit("only %d residues matched by number" % len(matched))
    crystal_in_frame = (np.array([c[2] for c, _ in matched]) @ T_ref[:3, :3].T
                        + T_ref[:3, 3])
    T_true, fit_rmsd = pc.kabsch(np.array([m[2] for _, m in matched]),
                                 crystal_in_frame)
    print("binder model on crystal binder: %d CA atoms, RMSD after fitting %.2f A"
          % (len(matched), fit_rmsd))
    print("  (that RMSD is the AlphaFold model vs the crystal conformation; "
          "T_true is the best rigid placement the model can reach)")

    # --- 3. the true interface patches ------------------------------------
    tsurf = ms.read_masif_ply(prep["target"]["ply"])
    bsurf = ms.read_masif_ply(resolve(a.binder, "ply"))
    bverts_true = bsurf["vertices"] @ T_true[:3, :3].T + T_true[:3, 3]

    t_tree = cKDTree(tsurf["vertices"])
    b_tree = cKDTree(bverts_true)
    d_b, _ = t_tree.query(bverts_true)
    d_t, _ = b_tree.query(tsurf["vertices"])
    b_iface = np.flatnonzero(d_b <= a.face_cutoff)
    t_iface = np.flatnonzero(d_t <= a.face_cutoff)
    print("\ntrue interface at %.1f A: %d of %d target vertices, %d of %d binder "
          "vertices" % (a.face_cutoff, len(t_iface), len(tsurf["vertices"]),
                        len(b_iface), len(bsurf["vertices"])))
    if len(t_iface) == 0 or len(b_iface) == 0:
        sys.exit("the two surfaces do not touch in the true placement; the "
                 "superposition or the frames must be wrong")

    # --- stage-1 question: would these patches ever be shortlisted? --------
    tdesc = np.load(prep["target"].get("desc_flipped") or
                    os.path.join(export, "data_preparation", "descriptors",
                                 target_id, "p1_desc_flipped.npy"))
    all_desc = {bid: np.load(resolve(bid, "desc")) for bid in manifest}
    bdesc = all_desc[a.binder]

    centers = prep["centers"]["vertices"]
    # distance of every (centre, any binder vertex) pair actually considered
    pool = []
    for c in centers:
        for bid, d in all_desc.items():
            pool.append(np.linalg.norm(d - tdesc[c], axis=1))
    pool = np.concatenate(pool)
    pool_sorted = np.sort(pool)

    true_pairs = []
    for t in t_iface:
        dd = np.linalg.norm(bdesc[b_iface] - tdesc[t], axis=1)
        k = int(np.argmin(dd))
        true_pairs.append((float(dd[k]), int(t), int(b_iface[k])))
    true_pairs.sort()
    best_true_dist = true_pairs[0][0]
    rank_in_pool = int(np.searchsorted(pool_sorted, best_true_dist) + 1)
    print("\nSTAGE 1 (descriptors)")
    print("-" * 70)
    print("closest descriptor distance between true interface patches: %.3f"
          % best_true_dist)
    print("its rank among the %d (chosen centre, binder vertex) pairs: %d"
          % (len(pool), rank_in_pool))
    print("Phase 4 aligns the best K pairs per centre (K=100 by default), so a "
          "true pair is reached only if its rank falls inside that.")
    in_centers = sorted(set(centers) & set(t_iface.tolist()))
    print("chosen target centres that lie in the true interface: %s"
          % (in_centers if in_centers else "NONE"))

    # --- stage-2 question: what does the scorer say about the truth? -------
    nn = p4.NumpyScoreNN(a.score_weights)
    rng = np.random.default_rng(a.seed)
    np.random.seed(a.seed)
    tidx = np.load(os.path.join(work, "patch_indices",
                                target_id + "_list_indices.npy"), allow_pickle=True)
    bidx = np.load(resolve(a.binder, "indices"), allow_pickle=True)

    tpcd = p4.load_surface(prep["target"]["ply"])
    bpcd = p4.load_surface(resolve(a.binder, "ply"))

    rows = []
    for desc_dist, t, b in true_pairs[:a.n_probe]:
        tpatch, td = p4.get_patch(tpcd, tidx, t, tdesc, flip=True)
        ttree = cKDTree(np.asarray(tpatch.points))
        # (i) the exact crystal-derived placement, no fitting
        spatch, sd = p4.get_patch(bpcd, bidx, b, bdesc)
        spatch_true = o3d.geometry.PointCloud(spatch)
        spatch_true.transform(T_true)
        score_true = p4.compute_nn_score(ttree, tpatch, spatch_true, td, sd, nn, rng)
        # (ii) the usual RANSAC + ICP from the same two patches
        rr = p4.ransac_align(spatch, tpatch, p4.make_feature(sd),
                             p4.make_feature(td), 1.0, a.ransac_iter, 0.999)
        icp = p4.icp_refine(spatch, tpatch, rr.transformation)
        T_fit = np.asarray(icp.transformation)
        spatch_fit = o3d.geometry.PointCloud(spatch)
        spatch_fit.transform(T_fit)
        score_fit = p4.compute_nn_score(ttree, tpatch, spatch_fit, td, sd, nn, rng)
        # how far the fitted placement is from the true one, over the binder CAs
        ca = np.array([m[2] for _, m in matched])
        err = np.linalg.norm((ca @ T_fit[:3, :3].T + T_fit[:3, 3])
                             - (ca @ T_true[:3, :3].T + T_true[:3, 3]), axis=1)
        rows.append({"target_vertex": t, "binder_vertex": b,
                     "desc_dist": desc_dist,
                     "score_true_placement": score_true,
                     "score_after_fitting": score_fit,
                     "icp_fitness": icp.fitness,
                     "rmsd_fit_vs_true": float(np.sqrt(np.mean(err ** 2)))})

    print("\nSTAGE 2 (alignment and scoring) on the true interface patches")
    print("-" * 70)
    print("  t_vtx  b_vtx  desc_dist   score(crystal pose)  score(RANSAC+ICP)   "
          "RMSD fit vs true")
    for r in rows:
        print("%7d %6d %10.3f %21.3f %18.3f %18.2f"
              % (r["target_vertex"], r["binder_vertex"], r["desc_dist"],
                 r["score_true_placement"], r["score_after_fitting"],
                 r["rmsd_fit_vs_true"]))

    best_true_score = max(r["score_true_placement"] for r in rows)
    best_fit_score = max(r["score_after_fitting"] for r in rows)
    best_fit_rmsd = min(r["rmsd_fit_vs_true"] for r in rows)
    print("\nRESULT")
    print("=" * 70)
    print("best CNN score of the crystal-derived placement : %.3f" % best_true_score)
    print("best CNN score after RANSAC+ICP from true patches: %.3f" % best_fit_score)
    print("closest fitted placement to the truth            : %.2f A CA RMSD"
          % best_fit_rmsd)
    out = {"binder": a.binder, "reference": ref, "peptide_rmsd": pep_rmsd,
           "model_vs_crystal_rmsd": fit_rmsd,
           "T_true": T_true.tolist(),
           "n_target_interface": int(len(t_iface)),
           "n_binder_interface": int(len(b_iface)),
           "best_true_desc_dist": best_true_dist,
           "desc_rank_in_considered_pool": rank_in_pool,
           "centers_in_true_interface": in_centers,
           "probes": rows}
    with open(os.path.join(out_dir, "probe_true_site.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote %s" % os.path.join(out_dir, "probe_true_site.json"))
    return out


if __name__ == "__main__":
    main()
