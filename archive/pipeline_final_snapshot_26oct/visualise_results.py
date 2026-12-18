#!/usr/bin/env python3
"""Turn the Phase 4 output for 1YCR into figures a person can look at.

Reads only real pipeline output -- nothing here is simulated or illustrative.
Every figure is labelled with what it does and does not establish, because the
1YCR positive control FAILS: no placement reproduces the crystal binding mode.

Run it with the Phase 4 virtual environment:

    & "C:\\Users\\visha\\.venvs\\phase4\\Scripts\\python.exe" visualise_results.py

Outputs PNGs plus a README into ./figures, and a PyMOL script for the 3D poses.
"""
import argparse
import csv
import json
import os
import sys
import textwrap

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Line3DCollection  # noqa: F401  (registers 3d)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "phase4"))
import masif_surface as ms                     # noqa: E402
from phase4_positive_control import (          # noqa: E402
    read_ca, align_by_sequence, kabsch)

# --------------------------------------------------------------------------
# Palette: the validated reference instance, light mode.
# Categorical slots 1-3 (blue / orange / aqua) clear the all-pairs gates;
# aqua is sub-3:1 on this surface, so every series is DIRECTLY LABELLED.
# --------------------------------------------------------------------------
SURFACE   = "#fcfcfb"
INK       = "#0b0b0b"
INK_2     = "#52514e"
MUTED     = "#898781"
GRID      = "#e1e0d9"
BASELINE  = "#c3c2b7"
BLUE      = "#2a78d6"
ORANGE    = "#eb6834"
AQUA      = "#1baf7a"
CRITICAL  = "#d03b3b"
REST      = "#c3c2b7"          # the un-highlighted many

KNOWN_BINDER = "MDM2Q00987_A"
RMSD_THRESHOLD = 5.0           # MaSIF's own "correct binding mode" cutoff

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "font.family": "sans-serif",
    "font.sans-serif": ["Segoe UI", "DejaVu Sans", "sans-serif"],
    "text.color": INK, "axes.labelcolor": INK_2,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.edgecolor": BASELINE, "axes.linewidth": 0.8,
    "grid.color": GRID, "grid.linewidth": 0.8,
    "figure.dpi": 140,
})


def style(ax, grid_axis="y"):
    """Recessive chrome: no top/right spines, hairline grid behind the marks."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(True, axis=grid_axis, zorder=0)
    ax.set_axisbelow(True)


def caption(fig, text, color=INK_2, width=112):
    """Footer note, hard-wrapped so it never runs off the canvas edges.

    Returns the fraction of figure height the note needs, to be passed as the
    bottom of tight_layout's rect -- otherwise the note lands on the x label.
    """
    wrapped = textwrap.wrap(text, width)
    fig.text(0.5, 0.012, "\n".join(wrapped), ha="center", va="bottom",
             fontsize=7.5, color=color, linespacing=1.5)
    return 0.05 + 0.032 * len(wrapped)


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------
def load_ranked(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        r["rank"] = int(r["rank"])
        r["nn_score"] = float(r["nn_score"])
        r["target_center"] = int(r["target_center"])
        r["n_contacts"] = int(r["n_contacts"])
        r["n_clashes"] = int(r["n_clashes"])
    return rows


def load_phase3(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        r["descriptor_distance"] = float(r["descriptor_distance"])
    return rows


NAMES = {}


def load_names(export_dir):
    """MDM2Q00987_A -> MDM2, from the export's own id_map.csv.

    Do NOT try to strip the UniProt accession by looking for the first digit:
    several gene names contain digits themselves (MDM2, S100A4, TAF9).
    """
    path = os.path.join(export_dir, "id_map.csv")
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            NAMES[row["structure_id"]] = row["protein"]
            NAMES[row["binder_id"]] = row["protein"]


def short(binder_id):
    """MDM2Q00987_A -> MDM2."""
    return NAMES.get(binder_id, NAMES.get(binder_id.split("_")[0], binder_id))


# --------------------------------------------------------------------------
# Figure 1 -- every placement, scored
# --------------------------------------------------------------------------
def fig_score_distribution(ranked, out):
    fig, ax = plt.subplots(figsize=(8, 4.4))
    style(ax)

    xs = np.array([r["rank"] for r in ranked])
    ys = np.array([r["nn_score"] for r in ranked])
    is_known = np.array([r["binder_id"] == KNOWN_BINDER for r in ranked])

    ax.scatter(xs[~is_known], ys[~is_known], s=9, c=REST, linewidths=0,
               label="the other 8 scaffolds", zorder=2)
    ax.scatter(xs[is_known], ys[is_known], s=14, c=BLUE, linewidths=0,
               label="MDM2 — the known binder", zorder=3)

    best = ranked[int(np.argmax(np.where(is_known, ys, -1)))]
    ax.annotate("MDM2's best placement\nrank %d of %d, score %.3f"
                % (best["rank"], len(ranked), best["nn_score"]),
                xy=(best["rank"], best["nn_score"]),
                xytext=(best["rank"] + 90, best["nn_score"] + 0.13),
                fontsize=8, color=INK,
                arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=0.9))

    ax.set_xlabel("placement, ranked by score")
    ax.set_ylabel("complementarity score (0–1)")
    ax.set_title("Phase 4 scored 1,000 placements of 9 scaffolds on the p53 peptide",
                 fontsize=11, color=INK, pad=10, loc="left")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK_2)
    pad = caption(fig, "A high score means the two surfaces fit each other, not that the pose is correct. "
                 "Four placements of other scaffolds outscore MDM2's best. See fig4 — none of these "
                 "placements, MDM2's included, reproduces the real binding mode.")
    fig.tight_layout(rect=(0, pad, 1, 1))
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------------------
# Figure 2 -- best score per scaffold
# --------------------------------------------------------------------------
def fig_best_per_binder(ranked, out):
    best = {}
    for r in ranked:
        b = r["binder_id"]
        if b not in best or r["nn_score"] > best[b]["nn_score"]:
            best[b] = r
    items = sorted(best.values(), key=lambda r: r["nn_score"])

    fig, ax = plt.subplots(figsize=(8, 4.4))
    style(ax, grid_axis="x")

    names = [short(r["binder_id"]) for r in items]
    vals = [r["nn_score"] for r in items]
    colors = [BLUE if r["binder_id"] == KNOWN_BINDER else REST for r in items]
    bars = ax.barh(names, vals, color=colors, height=0.68, zorder=2)

    for bar, v in zip(bars, vals):
        ax.text(v + 0.012, bar.get_y() + bar.get_height() / 2, "%.3f" % v,
                va="center", fontsize=8, color=INK_2)

    known_name = short(KNOWN_BINDER)
    if known_name in names:
        label = ax.get_yticklabels()[names.index(known_name)]
        label.set_color(INK)
        label.set_fontweight("bold")

    ax.set_xlabel("best complementarity score of any placement")
    ax.set_xlim(0, max(vals) * 1.18)
    ax.set_title("MDM2, the only scaffold known to bind this peptide, ranks 3rd of 9",
                 fontsize=11, color=INK, pad=10, loc="left")
    pad = caption(fig, "Ranked by each scaffold's single best-scoring placement. MDM2 scoring in the top three "
                 "is NOT a success: its best placement is 30 Å from the real binding site (fig4). "
                 "The eight others have no known affinity for this peptide, so their scores have nothing to be checked against.")
    fig.tight_layout(rect=(0, pad, 1, 1))
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------------------
# Figure 3 -- how Phase 4 reordered Phase 3
# --------------------------------------------------------------------------
def fig_rank_change(ranked, phase3, out):
    best = {}
    for r in ranked:
        b = short(r["binder_id"])
        if b not in best or r["nn_score"] > best[b]["nn_score"]:
            best[b] = r
    p4 = sorted(best, key=lambda b: -best[b]["nn_score"])
    p3 = [short(r["binder_id"]) for r in sorted(phase3, key=lambda r: r["descriptor_distance"])]
    common = [b for b in p3 if b in p4]

    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])

    for b in common:
        y0, y1 = p3.index(b) + 1, p4.index(b) + 1
        known = b == "MDM2"
        ax.plot([0, 1], [y0, y1], color=BLUE if known else REST,
                linewidth=2.0 if known else 1.4, zorder=3 if known else 2,
                solid_capstyle="round")
        ax.scatter([0, 1], [y0, y1], s=34 if known else 22,
                   color=BLUE if known else REST, linewidths=0,
                   zorder=4 if known else 2)
        ax.text(-0.04, y0, "%d. %s" % (y0, b), ha="right", va="center",
                fontsize=8.5, color=INK if known else INK_2,
                fontweight="bold" if known else "normal")
        ax.text(1.04, y1, "%s (%d)" % (b, y1), ha="left", va="center",
                fontsize=8.5, color=INK if known else INK_2,
                fontweight="bold" if known else "normal")

    ax.set_xlim(-0.42, 1.42)
    ax.set_ylim(len(common) + 0.6, 0.4)
    ax.text(0, 0.1, "Phase 3\nfingerprint distance", ha="center", va="bottom",
            fontsize=9, color=INK)
    ax.text(1, 0.1, "Phase 4\nbest 3D fit", ha="center", va="bottom",
            fontsize=9, color=INK)
    fig.suptitle("Fitting the candidates in 3D reorders the fingerprint shortlist",
                 fontsize=11, color=INK, x=0.02, ha="left", y=0.985)
    pad = caption(fig, "MDM2 moves from 5th on fingerprints alone to 3rd once each candidate is actually "
                 "placed in 3D. The movement shows the two stages disagree; it is not evidence either "
                 "ordering is right, because the one ranking we can check against reality is wrong (fig4).")
    fig.tight_layout(rect=(0, pad, 1, 0.93))
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------------------
# Figure 4 -- THE honest one: the control failure
# --------------------------------------------------------------------------
def fig_control_failure(control, out):
    poses = control["poses"]
    rmsd = np.array([p["rmsd_interface"] for p in poses])
    score = np.array([p["nn_score"] for p in poses])

    fig, ax = plt.subplots(figsize=(8, 4.8))
    style(ax, grid_axis="both")

    top = max(1.0, score.max() * 1.25)
    ax.axvspan(0, RMSD_THRESHOLD, color=CRITICAL, alpha=0.08, zorder=1)
    ax.axvline(RMSD_THRESHOLD, color=CRITICAL, linewidth=1.6, zorder=4)
    ax.text(RMSD_THRESHOLD + 0.6, top * 0.95,
            "← a correct pose would be in here\n    (MaSIF's own 5 Å cutoff)\n    "
            "THIS REGION IS EMPTY",
            fontsize=8.5, color=CRITICAL, va="top", fontweight="bold")

    ax.scatter(rmsd, score, s=26, c=BLUE, linewidths=0, alpha=0.85, zorder=3,
               label="MDM2 placements (%d)" % len(poses))

    closest = min(poses, key=lambda p: p["rmsd_interface"])
    scored = max(poses, key=lambda p: p["nn_score"])
    marks = [
        (closest, "closest to the truth\nrank %d, %.1f Å, score %.3f"
         % (closest["rank"], closest["rmsd_interface"], closest["nn_score"]), 0.18),
        (scored, "best scored\nrank %d, %.1f Å, score %.3f"
         % (scored["rank"], scored["rmsd_interface"], scored["nn_score"]), 0.10),
    ]
    for p, label, dy in marks:
        ax.scatter([p["rmsd_interface"]], [p["nn_score"]], s=90,
                   facecolors="none", edgecolors=INK, linewidths=1.2, zorder=5)
        ax.annotate(label, xy=(p["rmsd_interface"], p["nn_score"]),
                    xytext=(p["rmsd_interface"] + 4.5, p["nn_score"] + dy),
                    fontsize=8, color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=0.9))

    ax.set_xlim(0, max(rmsd) * 1.03)
    ax.set_ylim(0, top)
    ax.set_xlabel("interface RMSD from the real crystal structure (Å) — 0 would be perfect")
    ax.set_ylabel("complementarity score")
    ax.set_title("THE POSITIVE CONTROL FAILS: no placement of MDM2 is anywhere near the real site",
                 fontsize=11, color=CRITICAL, pad=10, loc="left")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK_2, loc="upper right")
    pad = caption(fig, "1YCR is a solved structure, so the right answer is known. The closest of %d MDM2 placements "
                 "is %.1f Å out, against a 5 Å threshold, and it scored almost nothing (%.3f). "
                 "Cause: the library uses untrimmed full-length AlphaFold models, and MDM2's residues 197–205 "
                 "sit inside the p53 cleft, so the true interface is not on the surface Phase 4 was given."
                 % (len(poses), closest["rmsd_interface"], closest["nn_score"]), color=INK)
    fig.tight_layout(rect=(0, pad, 1, 1))
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------------------
# Figure 5 -- the target surface and the patch centres Phase 4 tried
# --------------------------------------------------------------------------
def fig_target_surface(export_dir, centers_file, indices_file, out):
    ply = os.path.join(export_dir, "data_preparation", "01-benchmark_surfaces", "1YCR_A.ply")
    surf = ms.read_masif_ply(ply)
    v = surf["vertices"]
    centers = [int(x) for x in open(centers_file).read().split()]
    indices = np.load(indices_file, allow_pickle=True)

    patch = np.unique(np.concatenate([np.asarray(indices[c], dtype=int) for c in centers[:1]]))

    fig = plt.figure(figsize=(7.6, 6.2))
    ax = fig.add_subplot(111, projection="3d")
    ax.set_facecolor(SURFACE)

    mask = np.ones(len(v), bool)
    mask[patch] = False
    mask[centers] = False
    ax.scatter(v[mask, 0], v[mask, 1], v[mask, 2], s=6, c=MUTED, linewidths=0,
               alpha=0.45, depthshade=False)
    ax.scatter(v[patch, 0], v[patch, 1], v[patch, 2], s=11, c=AQUA, linewidths=0,
               alpha=0.95, depthshade=False)
    ax.scatter(v[centers, 0], v[centers, 1], v[centers, 2], s=58, c=ORANGE,
               linewidths=0, depthshade=False)

    mid = (v.max(0) + v.min(0)) / 2
    half = (v.max(0) - v.min(0)).max() / 2 * 0.62
    ax.set_xlim(mid[0] - half, mid[0] + half)
    ax.set_ylim(mid[1] - half, mid[1] + half)
    ax.set_zlim(mid[2] - half, mid[2] + half)
    ax.view_init(elev=20, azim=-60)
    ax.set_axis_off()

    fig.text(0.04, 0.925, "· the surface of the predicted p53 peptide — %d points" % len(v),
             fontsize=9, color=INK_2, va="top")
    fig.text(0.04, 0.888, "● the 10 candidate binding spots Phase 4 tried",
             fontsize=9, color=ORANGE, va="top", fontweight="bold")
    fig.text(0.04, 0.851, "● one 9 Å alignment patch, around the first spot (%d points)" % len(patch),
             fontsize=9, color=AQUA, va="top", fontweight="bold")

    fig.suptitle("Where Phase 4 looked on the target", fontsize=11.5, color=INK,
                 x=0.04, ha="left", y=0.985)
    pad = caption(fig, "A lone predicted peptide has no interface labels, so these 10 spots are not known "
                 "binding sites — they are Phase 3's best-matching vertices, standing in for ground truth. "
                 "This is the largest assumption in the stage.")
    fig.subplots_adjust(left=0.0, right=1.0, top=0.83, bottom=pad)
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------------------
# Figure 6 -- where Phase 4 put MDM2 vs where it really binds
# --------------------------------------------------------------------------
def fig_placement_vs_crystal(export_dir, out_dir_1ycr, out):
    ref = os.path.join(export_dir, "reference", "1YCR_real.pdb")
    tgt = os.path.join(export_dir, "data_preparation", "01-benchmark_pdbs", "1YCR_A.pdb")
    pose = os.path.join(out_dir_1ycr, "poses", "rank005_MDM2Q00987_A.pdb")
    if not os.path.exists(pose):
        print("  (skipping fig6: %s not found)" % pose)
        return False

    crystal = read_ca(ref)
    predicted = read_ca(tgt)
    pred_chain = predicted[sorted(predicted)[0]]

    # Which crystal chain is the peptide? The short one.
    pep_chain_id = min(crystal, key=lambda c: len(crystal[c]))
    bind_chain_id = max(crystal, key=lambda c: len(crystal[c]))

    pairs, _how = align_by_sequence(crystal[pep_chain_id], pred_chain)
    cry = np.array([crystal[pep_chain_id][i][2] for i, _ in pairs])
    pre = np.array([pred_chain[j][2] for _, j in pairs])
    T, rms = kabsch(cry, pre)          # crystal frame -> target frame

    R, t = T[:3, :3], T[:3, 3]
    crystal_res = crystal[bind_chain_id]
    crystal_binder = np.array([r[2] for r in crystal_res]) @ R.T + t
    lo, hi = crystal_res[0][0], crystal_res[-1][0]      # the structured domain, e.g. 25-109
    peptide = np.array([r[2] for r in pred_chain])

    placed_res = read_ca(pose)[sorted(read_ca(pose))[0]]
    placed = np.array([r[2] for r in placed_res])
    in_domain = np.array([lo <= r[0] <= hi for r in placed_res])

    fig = plt.figure(figsize=(8.0, 5.6))
    ax = fig.add_subplot(111, projection="3d")
    ax.set_facecolor(SURFACE)

    # the 400+ residues of tail that the crystal does not have at all
    ax.scatter(placed[~in_domain, 0], placed[~in_domain, 1], placed[~in_domain, 2],
               s=5, c=ORANGE, linewidths=0, alpha=0.20)
    # the real binding domain, where Phase 4 put it
    ax.scatter(placed[in_domain, 0], placed[in_domain, 1], placed[in_domain, 2],
               s=16, c=ORANGE, linewidths=0, alpha=0.95)
    # the same domain, where it actually belongs
    ax.scatter(crystal_binder[:, 0], crystal_binder[:, 1], crystal_binder[:, 2],
               s=16, c=AQUA, linewidths=0, alpha=0.95)
    ax.plot(peptide[:, 0], peptide[:, 1], peptide[:, 2], color=BLUE, linewidth=4.0,
            solid_capstyle="round", zorder=10)

    gap = float(np.linalg.norm(placed[in_domain].mean(0) - crystal_binder.mean(0)))

    ax.text2D(0.0, 1.02, "— the target peptide (p53), %d residues" % len(peptide),
              transform=ax.transAxes, fontsize=9, color=BLUE, va="bottom", fontweight="bold")
    ax.text2D(0.0, 0.97, "● MDM2's binding domain (res %d–%d) where it REALLY sits" % (lo, hi),
              transform=ax.transAxes, fontsize=9, color=AQUA, va="bottom", fontweight="bold")
    ax.text2D(0.0, 0.92, "● the same domain where PHASE 4 put it — %.0f Å away" % gap,
              transform=ax.transAxes, fontsize=9, color=ORANGE, va="bottom", fontweight="bold")
    ax.text2D(0.0, 0.87, "· the other %d residues of the full-length model (faint)"
              % int((~in_domain).sum()),
              transform=ax.transAxes, fontsize=8.5, color=MUTED, va="bottom")

    # Equal aspect, no dangling axes -- this is a structure, not a plot.
    allpts = np.vstack([placed, crystal_binder, peptide])
    mid = (allpts.max(0) + allpts.min(0)) / 2
    half = (allpts.max(0) - allpts.min(0)).max() / 2 * 0.44
    ax.set_xlim(mid[0] - half, mid[0] + half)
    ax.set_ylim(mid[1] - half, mid[1] + half)
    ax.set_zlim(mid[2] - half, mid[2] + half)
    ax.view_init(elev=18, azim=-62)
    ax.set_axis_off()

    ax.set_title("The known binder was placed on the wrong part of the peptide",
                 fontsize=11.5, color=CRITICAL, loc="left", pad=30)
    pad = caption(fig, "Both copies are in one frame, from superposing the crystal peptide on the predicted "
                 "one (%d Cα, %.2f Å). Phase 4's best-scored placement puts MDM2's binding domain %.0f Å "
                 "from where it belongs — 30.1 Å of interface RMSD. The faint cloud is the cause: the "
                 "library used the untrimmed %d-residue AlphaFold model, whose residues 197–205 fill the "
                 "cleft the peptide should occupy, so the real interface was never on the surface Phase 4 "
                 "searched." % (len(pairs), rms, gap, len(placed_res)), color=INK)
    fig.subplots_adjust(left=0.0, right=1.0, top=0.90, bottom=pad)
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    return True


# --------------------------------------------------------------------------
# PyMOL session script (cheap, text only -- PyMOL not required to generate it)
# --------------------------------------------------------------------------
def write_pymol(export_dir, out_dir_1ycr, path):
    rel = os.path.relpath
    base = os.path.dirname(path)
    lines = [
        "# Generated by visualise_results.py -- open with:  pymol view_poses.pml",
        "# The crystal complex and Phase 4's top poses, in the target's frame.",
        "bg_color white",
        "load %s, target_peptide" % rel(os.path.join(
            export_dir, "data_preparation", "01-benchmark_pdbs", "1YCR_A.pdb"), base).replace("\\", "/"),
        "load %s, crystal_complex" % rel(os.path.join(
            export_dir, "reference", "1YCR_real.pdb"), base).replace("\\", "/"),
    ]
    posedir = os.path.join(out_dir_1ycr, "poses")
    for name in sorted(os.listdir(posedir)) if os.path.isdir(posedir) else []:
        if name.endswith(".pdb"):
            lines.append("load %s, %s" % (
                rel(os.path.join(posedir, name), base).replace("\\", "/"), name[:-4]))
    lines += [
        "hide everything",
        "show cartoon",
        "color grey70",
        "color marine, target_peptide",
        "show surface, target_peptide",
        "set transparency, 0.5",
        "color salmon, rank005_MDM2Q00987_A",
        "# NOTE: align the crystal yourself to compare --",
        "#   align crystal_complex and chain B, target_peptide",
        "# The control FAILS: no pose reproduces the crystal binding mode.",
        "orient target_peptide",
    ]
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


# --------------------------------------------------------------------------
def write_readme(path, control, ranked, made):
    closest = min(control["poses"], key=lambda p: p["rmsd_interface"])
    scored = max(control["poses"], key=lambda p: p["nn_score"])
    with open(path, "w", encoding="utf-8") as f:
        f.write("""# Figures: Phase 4 on 1YCR

Generated by `../visualise_results.py` from the real pipeline output in
`../phase2_3_export/`. Nothing here is simulated, illustrative or hand-made.

## Read this before showing anyone a figure

**The positive control fails.** 1YCR is a solved structure, so we know where MDM2
really binds the p53 peptide. Of {n} MDM2 placements, the closest came
**{closest:.1f} Å** from the real binding mode, against the 5 Å threshold MaSIF
itself uses, and that placement scored {cscore:.3f} — essentially nothing. The
best-scoring MDM2 placement is **{sr:.1f} Å** out.

The cause is diagnosed, not guessed: the binder library was built from untrimmed,
full-length AlphaFold models, and in MDM2's model the disordered region around
residues 197–205 sits inside the p53-binding cleft. **The true interface is not on
the surface Phase 4 was given**, so no search could have found it.

## What these figures DO show

- The pipeline runs end to end on real data and produces ranked, scored, 3D placements.
- The alignment and scoring machinery works: it is MaSIF's own pretrained network,
  reproduced to 5.7e-8, and it ranks a synthetic known-answer test correctly.
- Fitting in 3D meaningfully reorders the fingerprint-only shortlist.
- Exactly how and by how much the control fails.

## What they DO NOT show

- **Any evidence that the pipeline ranks real binders correctly.** The one case
  where the answer is known came out wrong.
- Any binding affinity. The score is a surface-complementarity ranking, not an energy.
- Anything about the other eight scaffolds' real affinity — it is unknown, so their
  scores cannot be checked.

## The figures

| File | What it shows |
|---|---|
| `fig1_score_distribution.png` | all 1,000 placements by score, MDM2 highlighted |
| `fig2_best_score_per_binder.png` | each scaffold's best placement; MDM2 ranks 3rd of 9 |
| `fig3_phase3_vs_phase4_ranking.png` | how 3D fitting reorders the fingerprint shortlist |
| `fig4_control_failure.png` | **the key figure** — every MDM2 placement against its distance from the truth |
| `fig5_target_surface_and_centres.png` | the target surface and the 10 spots Phase 4 tried |
{fig6}
| `view_poses.pml` | PyMOL script loading the target, the crystal and the top 10 poses |

## Reproducing

```powershell
& "C:\\Users\\visha\\.venvs\\phase4\\Scripts\\python.exe" visualise_results.py
```

Needs `matplotlib` (in `../requirements-phase4.txt`). Regenerating the underlying
Phase 4 output needs the commands in `../GUIDE.md`; Phases 1–3 need Docker and
cannot run on this machine.
""".format(n=len(control["poses"]), closest=closest["rmsd_interface"],
           cscore=closest["nn_score"], sr=scored["rmsd_interface"],
           fig6=("| `fig6_placement_vs_crystal.png` | **the key figure in 3D** — "
                 "where Phase 4 put MDM2 versus where it really binds |" if made else "")))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--export-dir", default=os.path.join(HERE, "phase2_3_export"))
    ap.add_argument("--out-dir", default=os.path.join(HERE, "figures"))
    a = ap.parse_args(argv)

    run = os.path.join(a.export_dir, "phase4_out_1YCR")
    os.makedirs(a.out_dir, exist_ok=True)

    load_names(a.export_dir)
    ranked = load_ranked(os.path.join(run, "phase4_ranked.csv"))
    phase3 = load_phase3(os.path.join(a.export_dir, "shortlist.csv"))
    control = json.load(open(os.path.join(run, "positive_control.json")))

    print("read %d placements, %d Phase 3 rows, %d control poses"
          % (len(ranked), len(phase3), len(control["poses"])))

    fig_score_distribution(ranked, os.path.join(a.out_dir, "fig1_score_distribution.png"))
    print("  fig1 score distribution")
    fig_best_per_binder(ranked, os.path.join(a.out_dir, "fig2_best_score_per_binder.png"))
    print("  fig2 best score per scaffold")
    fig_rank_change(ranked, phase3, os.path.join(a.out_dir, "fig3_phase3_vs_phase4_ranking.png"))
    print("  fig3 ranking change")
    fig_control_failure(control, os.path.join(a.out_dir, "fig4_control_failure.png"))
    print("  fig4 control failure")
    fig_target_surface(a.export_dir,
                       os.path.join(a.export_dir, "phase4_inputs", "target_centers.txt"),
                       os.path.join(a.export_dir, "phase4_inputs", "patch_indices",
                                    "1YCR_A_list_indices.npy"),
                       os.path.join(a.out_dir, "fig5_target_surface_and_centres.png"))
    print("  fig5 target surface and centres")
    made = fig_placement_vs_crystal(a.export_dir, run,
                                    os.path.join(a.out_dir, "fig6_placement_vs_crystal.png"))
    if made:
        print("  fig6 placement vs crystal")

    write_pymol(a.export_dir, run, os.path.join(a.out_dir, "view_poses.pml"))
    write_readme(os.path.join(a.out_dir, "README.md"), control, ranked, made)
    print("\nwrote figures to %s" % a.out_dir)
    print("REMINDER: the 1YCR positive control FAILS; the figures are labelled accordingly.")


if __name__ == "__main__":
    main()
