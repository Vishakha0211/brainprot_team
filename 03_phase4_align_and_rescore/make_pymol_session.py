#!/usr/bin/env python3
"""Build a PyMOL session for Phase 4 poses.

Writes one PDB per object into `<out-dir>/pymol/` and a `view_poses.pml` script
that loads and colours them. The scene is exactly the one `make_pose_viewer.py`
puts in the HTML page -- target peptide, top-ranked placements, the crystal
binder moved into Phase 4's frame, and the closest-to-crystal placement -- so
the two can be compared object for object.

usage:
  pymol <out-dir>\\pymol\\view_poses.pml

  python make_pymol_session.py --out-dir ..\\02_phase2_3_surface_and_search\\phase2_3_export\\phase4_out_1YCR \\
                               --export-dir ..\\02_phase2_3_surface_and_search\\phase2_3_export
"""
import argparse
import os
import re

import make_pose_viewer as mv


def obj_name(model):
    """A PyMOL-safe object name that still reads as the label."""
    if model["id"] == "target":
        return "target_%s" % re.sub(r"\W+", "_", model["label"].split(" ")[0])
    if model["id"] == "answer":
        return "ANSWER_crystal_binder"
    if model["id"] == "crystalpep":
        return "crystal_peptide_check"
    rank, binder = model["label"].split(" — ")
    return "r%s_%s" % (rank.split()[1], re.sub(r"\W+", "_", binder))


def rgb(hex_colour):
    h = hex_colour.lstrip("#")
    return [int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4)]


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", required=True,
                    help="a phase4_align_rescore.py output folder")
    ap.add_argument("--export-dir", required=True,
                    help="the Phase 2/3 export the run used")
    ap.add_argument("--ranks", type=int, default=5,
                    help="how many top-ranked placements to include")
    ap.add_argument("--reference", default=None,
                    help="crystal complex PDB (default: the one in <export>/reference)")
    ap.add_argument("--dir", default=None,
                    help="output folder (default <out-dir>/pymol)")
    a = ap.parse_args(argv)

    print("MAKING A PYMOL SESSION")
    print("=" * 70)
    scene = mv.build_scene(a.out_dir, a.export_dir, a.ranks, a.reference)
    models = scene["models"]

    dest = os.path.abspath(a.dir or os.path.join(scene["out_dir"], "pymol"))
    os.makedirs(dest, exist_ok=True)

    lines = [
        "# Phase 4 placements on %s -- written by make_pymol_session.py" % scene["target_id"],
        "# %s" % scene["out_dir"],
        "reinitialize",
        "cd %s" % dest,  # so the loads below work from any working directory
        "bg_color white",
        "set cartoon_transparency, 0",
        "set ray_opaque_background, 0",
        "set two_sided_lighting, on",
        "",
    ]

    for m in models:
        name = obj_name(m)
        pdb = name + ".pdb"
        with open(os.path.join(dest, pdb), "w") as f:
            f.write("\n".join(m["pdb"].splitlines()) + "\nEND\n")

        col = "c_" + name
        r, g, b = rgb(m["colour"])
        lines.append("# %s -- %s" % (m["label"], m["note"]))
        lines.append("load %s, %s" % (pdb, name))
        lines.append("set_color %s, [%.3f, %.3f, %.3f]" % (col, r, g, b))
        lines.append("color %s, %s" % (col, name))
        lines.append("hide everything, %s" % name)
        lines.append("show cartoon, %s" % name)
        if m["style"] == "target":
            lines.append("show sticks, %s" % name)
            lines.append("set cartoon_transparency, 0, %s" % name)
        if m["style"] == "answer":
            lines.append("set cartoon_transparency, 0.45, %s" % name)
        if not m["on"]:
            lines.append("disable %s" % name)
        lines.append("")

    target = obj_name(models[0])
    lines += [
        "set cartoon_side_chain_helper, on",
        "orient %s" % target,
        "zoom visible, 5",  # the target alone crops the placements out of frame
        "deselect",
        "",
        "# The target peptide is the frame. ANSWER_crystal_binder is where the",
        "# real binder sits. A placement is right only if it lands on it.",
        "print 'loaded %d objects -- use the right-hand panel to toggle them'"
        % len(models),
    ]

    pml = os.path.join(dest, "view_poses.pml")
    with open(pml, "w") as f:
        f.write("\n".join(lines) + "\n")

    print("objects       : %s" % ", ".join(obj_name(m) for m in models))
    print("\nwrote %s" % pml)
    print("open it with:  pymol \"%s\"" % pml)
    return pml


if __name__ == "__main__":
    main()
