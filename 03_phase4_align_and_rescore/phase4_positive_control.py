#!/usr/bin/env python3
"""Positive control for Phase 4 on a target whose real complex is known (1YCR).

PHASE4_README.md says the stage stays unvalidated until a known complex is run
through it. This script is that check, and it needs no new MaSIF output: the
Phase 2/3 export already ships `reference/1YCR_real.pdb`, the crystal structure
of the p53 peptide bound to MDM2, and MDM2 is in the binder library.

How the comparison is made
--------------------------
Phase 4 works in the frame of the *predicted* peptide, the crystal structure is
in its own frame, so one superposition is needed first:

  1. match the crystal peptide chain to the predicted peptide by sequence and
     superpose their CA atoms (Kabsch).  The RMSD of that fit says how close
     ESMFold's peptide is to the crystal one -- the error floor for everything
     below.
  2. apply the same transform to the crystal binder chain.  That is where the
     binder should sit in Phase 4's frame: the answer.
  3. for every Phase 4 pose of that binder, move the binder model by the pose's
     transform and compare its CA atoms with the answer, matching residues by
     number (checked by residue name).  Two numbers are reported per pose:
       all-CA RMSD    over every residue present in the crystal chain;
       interface RMSD over the crystal residues whose CA is within 10 A of a
                      target CA, which is what MaSIF's own test_alignments()
                      measures.
  A pose under about 5 A interface RMSD is what the MaSIF benchmark counts as
  having found the true binding mode (second_stage_alignment_nn.py uses
  rmsd < 5.0).

usage:
  python phase4_positive_control.py --out-dir phase4_out --export-dir <export>
                                    [--binder MDM2Q00987_A]
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEP": "S", "TPO": "T", "PTR": "Y",
}


def read_ca(path):
    """{chain: [(resseq, resname, xyz), ...]} of CA atoms, file order."""
    out = {}
    seen = set()
    with open(path) as f:
        for line in f:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            if line[12:16] != " CA ":
                continue
            chain, resseq = line[21], int(line[22:26])
            if (chain, resseq) in seen:
                continue            # first altloc / first model only
            seen.add((chain, resseq))
            out.setdefault(chain, []).append(
                (resseq, line[17:20].strip(),
                 np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    return out


def sequence_of(residues):
    return "".join(THREE_TO_ONE.get(r[1], "X") for r in residues)


def kabsch(moving, fixed):
    """Rigid transform (4x4) that best maps `moving` onto `fixed`, plus the RMSD."""
    mc, fc = moving.mean(0), fixed.mean(0)
    H = (moving - mc).T @ (fixed - fc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    T = np.eye(4)
    T[:3, :3] = R
    T[:3, 3] = fc - R @ mc
    moved = moving @ R.T + T[:3, 3]
    rmsd = float(np.sqrt(np.mean(np.sum((moved - fixed) ** 2, axis=1))))
    return T, rmsd


def align_by_sequence(crystal, predicted):
    """Match a crystal chain to the predicted peptide chain by sequence.

    The predicted peptide is folded from the full RCSB entity sequence, the
    crystal chain is a contiguous piece of it, so a substring match gives the
    offset. Returns the index pairs (crystal position, predicted position).
    """
    cs, ps = sequence_of(crystal), sequence_of(predicted)
    start = ps.find(cs)
    if start >= 0:
        return [(i, start + i) for i in range(len(cs))], "crystal chain is a " \
               "substring of the predicted sequence at offset %d" % start
    # Fall back to the longest common substring of at least 5 residues.
    best = (0, 0, 0)
    for i in range(len(cs)):
        for j in range(len(ps)):
            k = 0
            while (i + k < len(cs) and j + k < len(ps) and cs[i + k] == ps[j + k]):
                k += 1
            if k > best[0]:
                best = (k, i, j)
    if best[0] < 5:
        sys.exit("cannot match the crystal peptide %r to the predicted peptide %r"
                 % (cs, ps))
    k, i, j = best
    return ([(i + t, j + t) for t in range(k)],
            "longest common stretch of %d residues (crystal %d.., predicted %d..)"
            % (k, crystal[i][0], predicted[j][0]))


def match_by_number(a, b):
    """Residues shared by number between two chains; errors if names disagree."""
    bb = {r[0]: r for r in b}
    pairs, mismatched = [], []
    for r in a:
        s = bb.get(r[0])
        if s is None:
            continue
        if r[1] != s[1]:
            mismatched.append("%d: %s vs %s" % (r[0], r[1], s[1]))
            continue
        pairs.append((r, s))
    return pairs, mismatched


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", required=True, help="a phase4_align_rescore.py output folder")
    ap.add_argument("--export-dir", required=True, help="unpacked phase4_export folder")
    ap.add_argument("--reference", default=None,
                    help="crystal complex PDB (default: the single file in "
                         "<export-dir>/reference)")
    ap.add_argument("--binder", default=None,
                    help="binder_id of the known binder (default: the binder whose "
                         "PDB sequence contains the crystal binder chain)")
    ap.add_argument("--target-chain", default=None,
                    help="chain of the target peptide in the crystal file "
                         "(default: the shortest chain)")
    ap.add_argument("--interface-cutoff", type=float, default=10.0)
    a = ap.parse_args(argv)

    export = os.path.abspath(a.export_dir)
    report_path = os.path.join(export, "phase4_inputs", "prepare_report.json")
    if not os.path.isfile(report_path):
        sys.exit("run phase4_prepare_inputs.py first (no %s)" % report_path)
    prep = json.load(open(report_path))
    target_pdb = prep["target"]["pdb"]

    ref = a.reference
    if ref is None:
        refdir = os.path.join(export, "reference")
        files = [f for f in sorted(os.listdir(refdir)) if f.lower().endswith(".pdb")] \
            if os.path.isdir(refdir) else []
        if len(files) != 1:
            sys.exit("give --reference: %r in %s" % (files, refdir))
        ref = os.path.join(refdir, files[0])

    crystal = read_ca(ref)
    predicted = read_ca(target_pdb)
    if len(predicted) != 1:
        sys.exit("the target PDB has chains %r, expected one" % sorted(predicted))
    pred_chain = next(iter(predicted))

    target_chain = a.target_chain or min(crystal, key=lambda c: len(crystal[c]))
    binder_chains = [c for c in crystal if c != target_chain]
    if len(binder_chains) != 1:
        sys.exit("the crystal file has chains %r; use --target-chain to say which "
                 "one is the peptide" % sorted(crystal))
    binder_chain = binder_chains[0]

    print("POSITIVE CONTROL")
    print("=" * 70)
    print("crystal complex : %s" % ref)
    print("  target chain  : %s (%d residues) %s"
          % (target_chain, len(crystal[target_chain]), sequence_of(crystal[target_chain])))
    print("  binder chain  : %s (%d residues, %d-%d)"
          % (binder_chain, len(crystal[binder_chain]),
             crystal[binder_chain][0][0], crystal[binder_chain][-1][0]))
    print("predicted target: %s chain %s (%d residues) %s"
          % (os.path.basename(target_pdb), pred_chain, len(predicted[pred_chain]),
             sequence_of(predicted[pred_chain])))

    # --- step 1: crystal frame -> Phase 4 (predicted peptide) frame -------
    pairs, how = align_by_sequence(crystal[target_chain], predicted[pred_chain])
    print("\nSTEP 1  superposing the crystal peptide on the predicted peptide")
    print("-" * 70)
    print("residue matching: %s (%d CA atoms)" % (how, len(pairs)))
    cry_pts = np.array([crystal[target_chain][i][2] for i, _ in pairs])
    pred_pts = np.array([predicted[pred_chain][j][2] for _, j in pairs])
    T_ref, pep_rmsd = kabsch(cry_pts, pred_pts)
    print("peptide CA RMSD after superposition: %.2f A" % pep_rmsd)
    print("  (this is the error floor: the predicted peptide is not the crystal one)")

    # --- step 2: where the binder should be -------------------------------
    cry_binder = crystal[binder_chain]
    answer = np.array([r[2] for r in cry_binder]) @ T_ref[:3, :3].T + T_ref[:3, 3]
    answer_res = [(r[0], r[1]) for r in cry_binder]
    tgt_ca = np.array([r[2] for r in predicted[pred_chain]])
    d_to_target = np.linalg.norm(answer[:, None, :] - tgt_ca[None, :, :],
                                 axis=2).min(axis=1)
    iface_mask = d_to_target <= a.interface_cutoff
    print("\nSTEP 2  the answer: crystal binder moved into Phase 4's frame")
    print("-" * 70)
    print("%d of %d binder residues are within %.0f A of the target (the interface set)"
          % (int(iface_mask.sum()), len(answer), a.interface_cutoff))
    if iface_mask.sum() < 5:
        sys.exit("fewer than 5 interface residues; the superposition looks wrong")

    # --- step 3: score every pose of that binder --------------------------
    with open(os.path.join(export, "phase4_inputs", "binders.csv"), newline="") as f:
        manifest = {r["binder_id"]: r for r in csv.DictReader(f)}
    work = os.path.join(export, "phase4_inputs")

    def binder_model(binder_id):
        p = manifest[binder_id]["pdb"]
        return read_ca(p if os.path.isabs(p) else os.path.join(work, p))

    if a.binder is None:
        cry_seq = sequence_of(cry_binder)
        probe = cry_seq[:20]
        hits = [bid for bid in manifest
                if any(probe in sequence_of(ch) for ch in binder_model(bid).values())]
        if len(hits) != 1:
            sys.exit("give --binder: candidates matching the crystal binder "
                     "sequence were %r" % hits)
        a.binder = hits[0]
    print("\nSTEP 3  Phase 4 poses of the known binder %s" % a.binder)
    print("-" * 70)

    model = binder_model(a.binder)
    if len(model) != 1:
        sys.exit("binder model has chains %r, expected one" % sorted(model))
    model_res = next(iter(model.values()))
    matched, mismatched = match_by_number(cry_binder, model_res)
    if mismatched:
        print("WARNING: residue names disagree at %d positions (%s%s); numbering "
              "of the model and the crystal may not line up"
              % (len(mismatched), ", ".join(mismatched[:5]),
                 " ..." if len(mismatched) > 5 else ""))
    if len(matched) < 10:
        sys.exit("only %d residues match by number between the crystal binder and "
                 "the binder model; cannot measure RMSD" % len(matched))
    print("residues matched by number: %d of %d crystal residues"
          % (len(matched), len(cry_binder)))

    answer_by_res = {res: answer[i] for i, res in enumerate(answer_res)}
    iface_by_res = {res: bool(iface_mask[i]) for i, res in enumerate(answer_res)}
    want = np.array([answer_by_res[(c[0], c[1])] for c, _ in matched])
    have = np.array([m[2] for _, m in matched])
    is_iface = np.array([iface_by_res[(c[0], c[1])] for c, _ in matched])

    poses = json.load(open(os.path.join(a.out_dir, "phase4_transforms.json")))
    rows = []
    for pose in poses:
        if pose["binder_id"] != a.binder:
            continue
        T = np.array(pose["transformation_binder_to_target"])
        moved = have @ T[:3, :3].T + T[:3, 3]
        err = np.linalg.norm(moved - want, axis=1)
        rows.append({
            "rank": pose["rank"],
            "nn_score": pose["nn_score"],
            "binder_vertex": pose["binder_vertex"],
            "target_center": pose["target_center"],
            "rmsd_all_ca": float(np.sqrt(np.mean(err ** 2))),
            "rmsd_interface": float(np.sqrt(np.mean(err[is_iface] ** 2))),
        })

    if not rows:
        print("NOT FOUND: %s does not appear in %s/phase4_transforms.json at all."
              % (a.binder, a.out_dir))
        print("The control FAILS at stage 1/2: the known binder was not even "
              "ranked. Look at the full ranking in phase4_ranked.csv.")
        return {"found": False}

    rows.sort(key=lambda r: r["rank"])
    print("\n rank  score  binder_vertex  target_centre   RMSD(all CA)  RMSD(interface)")
    for r in rows[:20]:
        print("%5d %6.3f %14d %14d %13.2f %16.2f"
              % (r["rank"], r["nn_score"], r["binder_vertex"], r["target_center"],
                 r["rmsd_all_ca"], r["rmsd_interface"]))

    best = min(rows, key=lambda r: r["rmsd_interface"])
    top = rows[0]
    print("\nRESULT")
    print("=" * 70)
    print("best rank of %s in the Phase 4 output : %d of %d poses listed"
          % (a.binder, top["rank"], len(poses)))
    print("its interface RMSD at that rank        : %.2f A" % top["rmsd_interface"])
    print("closest pose to the crystal mode       : rank %d, interface RMSD %.2f A, "
          "score %.3f" % (best["rank"], best["rmsd_interface"], best["nn_score"]))
    print("predicted-vs-crystal peptide RMSD      : %.2f A (error floor)" % pep_rmsd)
    verdict = ("the true binding mode IS among the Phase 4 poses (interface RMSD "
               "< 5 A, MaSIF's own threshold)" if best["rmsd_interface"] < 5.0 else
               "NO pose reproduces the crystal binding mode (best interface RMSD "
               ">= 5 A). Phase 4 ranks shape-complementary placements, but on this "
               "known complex it did not find the real one.")
    print("verdict: " + verdict)

    out = {"binder": a.binder, "reference": ref, "peptide_rmsd": pep_rmsd,
           "residues_matched": len(matched),
           "n_interface_residues": int(iface_mask.sum()),
           "poses": rows, "best_by_rmsd": best, "best_rank": top,
           "verdict": verdict, "found": True}
    with open(os.path.join(a.out_dir, "positive_control.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("\nwrote %s" % os.path.join(a.out_dir, "positive_control.json"))
    return out


if __name__ == "__main__":
    main()
