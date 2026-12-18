#!/usr/bin/env python3
"""Turn the real Phase 2/3 export into the inputs Phase 4 needs.

Reads an unpacked `phase4_export` folder (the output of Pipeline.py's
`export_for_phase4`) and produces:

  <work>/patch_indices/<ID>_list_indices.npy   geodesic patch lists, rebuilt from
                                               the .ply meshes (see masif_surface.py)
  <work>/binders.csv                           the manifest phase4_align_rescore.py reads
  <work>/target_centers.txt                    target patch centres to align at
  <work>/prepare_report.json                   what was found, checked and assumed

Why the patch lists are rebuilt: the export left `p1_list_indices.npy` out on
purpose, and MaSIF cannot be re-run here (it needs the pablogainza/masif Docker
image; Docker is not installed on this machine).  They are recomputed from the
mesh with MaSIF's own algorithm instead -- see the header of masif_surface.py.

Target centres.  MaSIF's own single-target script (pdl1_benchmark_nn.py) picks
the centre as the patch with the highest mean MaSIF-site interface score.  That
is not available here: a lone peptide gets `iface = 0` everywhere from
save_ply.py, and the export's p1_iface_labels.npy are all zeros.  The honest
substitute is Phase 3's own answer: the target vertices of the closest
descriptor pairs in `shortlist_patches.csv`.  That is the default (`--centers
shortlist`).  `--centers near-residues` restricts them to vertices near chosen
residues (use this when the binding region is known, e.g. a phospho-site), and
`--centers all` passes every target vertex.

usage:
  python phase4_prepare_inputs.py --export-dir <path to phase4_export>
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

import masif_surface as ms


def find_target(export_dir):
    """The target is the only structure with a p1_desc_flipped.npy."""
    desc_root = os.path.join(export_dir, "data_preparation", "descriptors")
    if not os.path.isdir(desc_root):
        sys.exit("no data_preparation/descriptors in %s -- is this a "
                 "phase4_export folder?" % export_dir)
    flipped = [d for d in sorted(os.listdir(desc_root))
               if os.path.isfile(os.path.join(desc_root, d, "p1_desc_flipped.npy"))]
    if len(flipped) != 1:
        sys.exit("expected exactly one structure with p1_desc_flipped.npy "
                 "(the target), found %r" % flipped)
    return flipped[0]


def structure_paths(export_dir, structure_id):
    prep = os.path.join(export_dir, "data_preparation")
    return {
        "ply": os.path.join(prep, "01-benchmark_surfaces", structure_id + ".ply"),
        "pdb": os.path.join(prep, "01-benchmark_pdbs", structure_id + ".pdb"),
        "desc_straight": os.path.join(prep, "descriptors", structure_id,
                                      "p1_desc_straight.npy"),
        "desc_flipped": os.path.join(prep, "descriptors", structure_id,
                                     "p1_desc_flipped.npy"),
    }


def read_shortlist_pairs(export_dir):
    """shortlist_patches.csv: the closest descriptor pairs over the whole library."""
    path = os.path.join(export_dir, "shortlist_patches.csv")
    if not os.path.isfile(path):
        path = os.path.join(export_dir, "shortlist.csv")
    if not os.path.isfile(path):
        return [], None
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    pairs = [(float(r["descriptor_distance"]), r["binder_id"],
              int(r["target_vertex"]), int(r["vertex_index"])) for r in rows]
    return pairs, os.path.basename(path)


def read_id_map(export_dir):
    path = os.path.join(export_dir, "id_map.csv")
    if not os.path.isfile(path):
        return {}
    with open(path, newline="") as f:
        return {r["binder_id"]: r for r in csv.DictReader(f)}


def residue_atom_coords(pdb_path, wanted=None):
    """Heavy-atom coordinates per (chain, resseq) from a PDB file."""
    out = {}
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            name = line[12:16].strip()
            if name.lstrip("0123456789").startswith("H"):
                continue
            key = (line[21], int(line[22:26]))
            if wanted is not None and key not in wanted:
                continue
            out.setdefault(key, []).append(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return {k: np.asarray(v) for k, v in out.items()}


def centers_near_residues(ply_path, pdb_path, residues, cutoff):
    """Target vertices within `cutoff` A of any heavy atom of the given residues.

    `residues` is a list like ['A:19', 'A:23'] or ['19', '23'] (chain assumed
    to be the single chain of the file).
    """
    surf = ms.read_masif_ply(ply_path)
    chains = set()
    with open(pdb_path) as f:
        for line in f:
            if line.startswith(("ATOM  ", "HETATM")):
                chains.add(line[21])
    wanted = set()
    for item in residues:
        if ":" in item:
            chain, num = item.split(":", 1)
        else:
            if len(chains) != 1:
                sys.exit("the target PDB has chains %r, so give residues as "
                         "CHAIN:NUMBER" % sorted(chains))
            chain, num = next(iter(chains)), item
        wanted.add((chain, int(num)))
    coords = residue_atom_coords(pdb_path, wanted)
    missing = sorted(wanted - set(coords))
    if missing:
        sys.exit("these residues are not in %s: %s"
                 % (os.path.basename(pdb_path),
                    ", ".join("%s:%d" % m for m in missing)))
    atoms = np.vstack([coords[k] for k in sorted(coords)])
    d = np.linalg.norm(surf["vertices"][:, None, :] - atoms[None, :, :],
                       axis=2).min(axis=1)
    return np.flatnonzero(d <= cutoff).tolist()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--export-dir", required=True,
                    help="unpacked phase4_export folder")
    ap.add_argument("--work-dir", default=None,
                    help="where to write the prepared inputs "
                         "(default <export-dir>/phase4_inputs)")
    ap.add_argument("--radius", type=float, default=ms.MASIF_SITE_RADIUS,
                    help="geodesic patch radius in A for the ALIGNMENT patches "
                         "(MaSIF's second stage uses 9.0)")
    ap.add_argument("--max-vertices", type=int, default=ms.MASIF_SITE_MAX_VERTICES,
                    help="points per patch (MaSIF's second stage uses 100)")
    ap.add_argument("--centers", default="shortlist",
                    choices=["shortlist", "near-residues", "all"],
                    help="how to choose the target patch centres")
    ap.add_argument("--n-centers", type=int, default=10,
                    help="with --centers shortlist: how many distinct target "
                         "vertices to keep, best descriptor pair first")
    ap.add_argument("--residues", nargs="*", default=None,
                    help="with --centers near-residues: residues of the target, "
                         "e.g. A:19 A:23")
    ap.add_argument("--residue-cutoff", type=float, default=5.0,
                    help="with --centers near-residues: distance in A")
    a = ap.parse_args(argv)

    export_dir = os.path.abspath(a.export_dir)
    work = os.path.abspath(a.work_dir or os.path.join(export_dir, "phase4_inputs"))
    idx_dir = os.path.join(work, "patch_indices")
    os.makedirs(idx_dir, exist_ok=True)

    target_id = find_target(export_dir)
    id_map = read_id_map(export_dir)
    pairs, pairs_file = read_shortlist_pairs(export_dir)

    print("PHASE 4 INPUT PREPARATION")
    print("=" * 70)
    print("export folder : %s" % export_dir)
    print("work folder   : %s" % work)
    print("target        : %s" % target_id)
    print("alignment patches: %.1f A, at most %d points "
          "(MaSIF second-stage setting)" % (a.radius, a.max_vertices))

    # ---- target ----------------------------------------------------------
    tp = structure_paths(export_dir, target_id)
    for key in ("ply", "pdb", "desc_flipped"):
        if not os.path.isfile(tp[key]):
            sys.exit("target file missing: %s" % tp[key])
    target_surf = ms.read_masif_ply(tp["ply"])
    n_target = len(target_surf["vertices"])
    target_desc = np.load(tp["desc_flipped"])
    if target_desc.shape[0] != n_target:
        sys.exit("target: %d descriptor rows but %d surface vertices"
                 % (target_desc.shape[0], n_target))
    if target_surf["normals"] is None:
        sys.exit("target .ply has no normals")

    print("\nREBUILDING PATCH INDEX LISTS")
    print("-" * 70)
    ms.patch_indices_for_ply(
        tp["ply"], os.path.join(idx_dir, target_id + "_list_indices.npy"),
        a.radius, a.max_vertices)

    # ---- binders ---------------------------------------------------------
    prep = os.path.join(export_dir, "data_preparation")
    binder_ids = sorted(
        d for d in os.listdir(os.path.join(prep, "descriptors"))
        if d != target_id
        and os.path.isfile(os.path.join(prep, "descriptors", d, "p1_desc_straight.npy")))
    if not binder_ids:
        sys.exit("no binders found in %s" % os.path.join(prep, "descriptors"))

    rows = []
    checks = []
    for structure_id in binder_ids:
        bp = structure_paths(export_dir, structure_id)
        for key in ("ply", "pdb", "desc_straight"):
            if not os.path.isfile(bp[key]):
                sys.exit("binder %s: missing %s" % (structure_id, bp[key]))
        surf = ms.read_masif_ply(bp["ply"])
        desc = np.load(bp["desc_straight"])
        problems = []
        if surf["normals"] is None:
            problems.append("no normals in the .ply")
        if desc.shape[0] != len(surf["vertices"]):
            problems.append("%d descriptor rows but %d vertices"
                            % (desc.shape[0], len(surf["vertices"])))
        if desc.shape[1] != target_desc.shape[1]:
            problems.append("descriptor width %d, target has %d"
                            % (desc.shape[1], target_desc.shape[1]))
        expected = id_map.get(structure_id.rsplit("_", 1)[0], {}).get("n_vertices")
        if expected and int(expected) != len(surf["vertices"]):
            problems.append("id_map.csv says %s vertices, the .ply has %d"
                            % (expected, len(surf["vertices"])))
        if problems:
            sys.exit("binder %s: %s" % (structure_id, "; ".join(problems)))

        out_idx = os.path.join(idx_dir, structure_id + "_list_indices.npy")
        ms.patch_indices_for_ply(bp["ply"], out_idx, a.radius, a.max_vertices)
        rows.append({"binder_id": structure_id,
                     "ply": os.path.relpath(bp["ply"], work).replace("\\", "/"),
                     "desc": os.path.relpath(bp["desc_straight"], work).replace("\\", "/"),
                     "indices": os.path.relpath(out_idx, work).replace("\\", "/"),
                     "pdb": os.path.relpath(bp["pdb"], work).replace("\\", "/")})
        checks.append({"binder_id": structure_id,
                       "n_vertices": int(len(surf["vertices"])),
                       "descriptor_shape": list(desc.shape)})

    manifest = os.path.join(work, "binders.csv")
    with open(manifest, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["binder_id", "ply", "desc", "indices", "pdb"])
        w.writeheader()
        w.writerows(rows)

    # ---- target centres --------------------------------------------------
    print("\nTARGET PATCH CENTRES")
    print("-" * 70)
    iface = target_surf.get("iface")
    iface_note = None
    if iface is not None and np.allclose(iface, 0.0):
        iface_note = ("the target .ply carries iface = 0 everywhere, so MaSIF's "
                      "own centre rule (highest mean interface score) cannot be used")
        print("note: " + iface_note)

    if a.centers == "all":
        centers = list(range(n_target))
        how = "every one of the %d target vertices" % n_target
    elif a.centers == "near-residues":
        if not a.residues:
            sys.exit("--centers near-residues needs --residues")
        centers = centers_near_residues(tp["ply"], tp["pdb"], a.residues,
                                        a.residue_cutoff)
        how = ("the %d vertices within %.1f A of residues %s"
               % (len(centers), a.residue_cutoff, " ".join(a.residues)))
    else:
        if not pairs:
            sys.exit("no shortlist file in the export, so --centers shortlist "
                     "cannot be used")
        seen, centers = set(), []
        for _, _, tv, _ in sorted(pairs):
            if tv not in seen:
                seen.add(tv)
                centers.append(tv)
            if len(centers) >= a.n_centers:
                break
        how = ("the %d best distinct target vertices of Phase 3's %s"
               % (len(centers), pairs_file))
    if not centers:
        sys.exit("no target centres were selected")
    bad = [c for c in centers if not 0 <= c < n_target]
    if bad:
        sys.exit("target vertex %r is outside the surface (0..%d)"
                 % (bad[0], n_target - 1))

    centers_file = os.path.join(work, "target_centers.txt")
    with open(centers_file, "w") as f:
        f.write("\n".join(str(c) for c in centers) + "\n")
    print("chose %s" % how)
    print("centres: %s" % ", ".join(str(c) for c in centers[:20])
          + (" ..." if len(centers) > 20 else ""))

    report = {
        "export_dir": export_dir,
        "target": {"structure_id": target_id, "n_vertices": int(n_target),
                   "descriptor_shape": list(target_desc.shape),
                   "ply": tp["ply"], "pdb": tp["pdb"],
                   "desc_flipped": tp["desc_flipped"],
                   "desc_straight": tp["desc_straight"],
                   "indices": os.path.join(idx_dir, target_id + "_list_indices.npy")},
        "binders": checks,
        "alignment_patches": {"radius": a.radius, "max_vertices": a.max_vertices,
                              "source": "recomputed from the .ply meshes with "
                                        "MaSIF's algorithm (Docker not available "
                                        "to re-run MaSIF itself)"},
        "centers": {"mode": a.centers, "how": how, "vertices": centers},
        "iface_note": iface_note,
        "manifest": manifest,
        "centers_file": centers_file,
    }
    with open(os.path.join(work, "prepare_report.json"), "w") as f:
        json.dump(report, f, indent=1)

    print("\nREADY")
    print("=" * 70)
    print("binders    : %d  (%s)" % (len(rows), manifest))
    print("centres    : %d  (%s)" % (len(centers), centers_file))
    print("\nnext:\n  python phase4_align_rescore.py \\\n"
          "    --target-ply   %s \\\n"
          "    --target-desc  %s \\\n"
          "    --target-indices %s \\\n"
          "    --target-pdb   %s \\\n"
          "    --manifest     %s \\\n"
          "    --centers-file %s \\\n"
          "    --score-weights score_nn_weights.npz --out phase4_out"
          % (tp["ply"], tp["desc_flipped"],
             os.path.join(idx_dir, target_id + "_list_indices.npy"),
             tp["pdb"], manifest, centers_file))
    return report


if __name__ == "__main__":
    main()
