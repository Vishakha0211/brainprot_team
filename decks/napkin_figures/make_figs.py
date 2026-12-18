"""Generate deck figures from the real Phase 2/3 export.

usage: python make_figs.py <export_dir> <out_dir>
"""
import sys, os, json
import numpy as np
from common import (ACCENT, MASIF, WARN, AMBER, GREY, DARK, BINDERS, TARGET_CENTERS,
                    style, read_ply, geodesic_patch, read_pdb_atoms, kabsch, tri_shade)

EXP, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
plt = style()
P = lambda *a: os.path.join(EXP, *a)
SURF = lambda sid: P("data_preparation", "01-benchmark_surfaces", sid + ".ply")
notes = {}


def save(fig, name, caption):
    path = os.path.join(OUT, name)
    fig.savefig(path)
    plt.close(fig)
    notes[name] = caption
    print("wrote", name, "|", caption)


tgt = read_ply(SURF("1YCR_A"))
F = tgt["_faces"]
X = tgt["xyz"]
print("target vertices", len(X), "faces", len(F))

# ---------------------------------------------------------------- fig 06
atoms = read_pdb_atoms(P("data_preparation", "01-benchmark_pdbs", "1YCR_A.pdb"))
fig, ax = plt.subplots(1, 3, figsize=(11, 3.8))
heavy = atoms["element"] != "H"
a = atoms["xyz"][heavy]
ax[0].scatter(a[:, 0], a[:, 1], s=90, c="#9aa4ae", edgecolors="white", linewidths=0.4,
              zorder=2, alpha=0.95)
ax[0].set_aspect("equal"); ax[0].axis("off")
ax[0].set_title("atoms\n%d heavy atoms" % heavy.sum())
tri_shade(ax[1], X, F, edge="#ffffff", lw=0.25)
ax[1].set_title("surface mesh\n%d vertices, %d faces" % (len(X), len(F)))
tri_shade(ax[2], X, F, alpha=0.9)
step = max(1, len(X) // 90)
s = np.arange(0, len(X), step)
ax[2].quiver(X[s, 0], X[s, 1], tgt["normals"][s, 0], tgt["normals"][s, 1],
             color=ACCENT, width=0.004, scale=28, zorder=5)
ax[2].set_title("vertex normals\nwhich way is 'out'")
fig.suptitle("Phase 2: the predicted peptide 1YCR_A, from atoms to an annotated mesh",
             fontsize=12, fontweight="bold", y=1.03)
save(fig, "f06_atoms_to_mesh.png",
     "Slide 6. Real 1YCR_A surface: %d heavy atoms, %d vertices, %d triangles, with "
     "every vertex's outward normal." % (heavy.sum(), len(X), len(F)))

# ---------------------------------------------------------------- fig 07
feat = [("charge", "electrostatics (APBS)", "coolwarm_r", "e units"),
        ("hbond", "H-bond donor / acceptor", "PuOr", "index"),
        ("hphob", "hydropathy", "BrBG_r", "Kyte-Doolittle")]
fig, ax = plt.subplots(1, 3, figsize=(11, 4.0))
for k, (key, title, cmap, unit) in enumerate(feat):
    v = tgt[key]
    pc = tri_shade(ax[k], X, F, vals=v, cmap=cmap)
    ax[k].set_title("%s\nrange %.2f to %.2f" % (title, v.min(), v.max()))
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    sm = ScalarMappable(cmap=cmap, norm=Normalize(np.percentile(v, 2), np.percentile(v, 98)))
    cb = fig.colorbar(sm, ax=ax[k], fraction=0.04, pad=0.02)
    cb.set_label(unit, fontsize=8); cb.ax.tick_params(labelsize=7)
fig.suptitle("Phase 2: three of the five features, on the real target surface",
             fontsize=12, fontweight="bold", y=1.02)
save(fig, "f07_features_on_surface.png",
     "Slide 7 / Slide 14. The chemistry features actually stored in 1YCR_A.ply. "
     "Shape index and distance-dependent curvature live in the 12 A precomputation, "
     "not in the .ply, so they are not shown.")

# phosphate check, if a SEP is present
sep = atoms["resname"] == "SEP"
if sep.any():
    psite = atoms["xyz"][sep].mean(0)
    d = np.linalg.norm(X - psite, axis=1)
    near = d < 6.0
    notes["_sep"] = ("charge near SEP %.3f vs elsewhere %.3f"
                     % (tgt["charge"][near].mean(), tgt["charge"][~near].mean()))
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    tri_shade(ax, X, F, vals=tgt["charge"], cmap="coolwarm_r")
    ax.scatter(*psite[:2], s=220, marker="*", c=WARN, edgecolors="white",
               linewidths=0.8, zorder=10, label="phosphoserine (SEP)")
    ax.legend(loc="lower center", fontsize=9)
    ax.set_title("Electrostatics around the phosphate\nmean charge near SEP %.3f, "
                 "elsewhere %.3f" % (tgt["charge"][near].mean(), tgt["charge"][~near].mean()))
    save(fig, "f14_phosphate_charge.png",
         "Slide 14. The honesty check on the hand-patched phosphate chemistry, "
         "recomputed from the shipped surface: " + notes["_sep"] + ".")

# ---------------------------------------------------------------- fig 08
c = TARGET_CENTERS[0]
patch, dist = geodesic_patch(X, F, c, 9.0, 100)
fig, ax = plt.subplots(1, 2, figsize=(9.2, 4.3))
tri_shade(ax[0], X, F, vals=np.minimum(dist, 20), cmap="viridis_r")
ax[0].scatter(*X[c, :2], s=120, marker="o", c=WARN, edgecolors="white", zorder=9)
ax[0].set_title("geodesic distance from vertex %d\n(Dijkstra over mesh edges)" % c)
tri_shade(ax[1], X, F, alpha=0.75)
ax[1].scatter(X[patch, 0], X[patch, 1], s=16, c=ACCENT, zorder=6,
              label="patch: %d vertices" % len(patch))
ax[1].scatter(*X[c, :2], s=130, marker="o", c=WARN, edgecolors="white", zorder=9,
              label="centre vertex %d" % c)
ax[1].legend(loc="lower center", fontsize=9)
ax[1].set_title("the 9 A / 100-point alignment patch\nthe unit Phase 4 works in")
fig.suptitle("Phase 4 patch construction, rebuilt with MaSIF's own rule",
             fontsize=12, fontweight="bold", y=1.02)
save(fig, "f08_geodesic_patch.png",
     "Slide 8 / Slide 20. One real patch: %d vertices within 9 A geodesic of vertex %d, "
     "built by the same Dijkstra rule masif_surface.py uses." % (len(patch), c))

# ---------------------------------------------------------------- fig 09 + 17
straight = np.load(P("data_preparation", "descriptors", "1YCR_A", "p1_desc_straight.npy"))
flipped = np.load(P("data_preparation", "descriptors", "1YCR_A", "p1_desc_flipped.npy"))
straight = straight.reshape(-1, straight.shape[-1])
flipped = flipped.reshape(-1, flipped.shape[-1])
fig, ax = plt.subplots(figsize=(7.6, 4.2))
im = ax.imshow(straight.T, aspect="auto", cmap="magma", interpolation="nearest")
ax.set_xlabel("surface vertex (patch)"); ax.set_ylabel("descriptor dimension")
ax.set_title("The target's fingerprints: %d patches x %d numbers" % straight.shape)
fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02, label="descriptor value")
save(fig, "f09_descriptor_matrix.png",
     "Slide 9. The real descriptor matrix for 1YCR_A, shape %s, straight out of "
     "MaSIF's pretrained network." % (straight.shape,))

fig, ax = plt.subplots(1, 2, figsize=(10, 4.0))
ax[0].imshow(np.vstack([straight[TARGET_CENTERS], flipped[TARGET_CENTERS]]),
             aspect="auto", cmap="magma", interpolation="nearest")
ax[0].axhline(len(TARGET_CENTERS) - 0.5, color="white", lw=2)
ax[0].set_yticks([len(TARGET_CENTERS) / 2 - 0.5, 1.5 * len(TARGET_CENTERS) - 0.5])
ax[0].set_yticklabels(["straight\n(looks like us)", "flipped\n(the ideal partner)"])
ax[0].set_xlabel("descriptor dimension")
ax[0].set_title("Same 10 patches, two descriptions")
cos = (straight * flipped).sum(1) / (np.linalg.norm(straight, axis=1) *
                                     np.linalg.norm(flipped, axis=1) + 1e-9)
ax[1].hist(cos, bins=40, color=MASIF, alpha=0.85)
ax[1].axvline(np.median(cos), color=WARN, lw=2,
              label="median %.2f" % np.median(cos))
ax[1].set_xlabel("cosine similarity, straight vs flipped descriptor")
ax[1].set_ylabel("vertices")
ax[1].legend()
ax[1].set_title("The flip is not a sign change\nit is a different vector per patch")
fig.suptitle("Phase 3: inversion, as MaSIF actually does it (p1_desc_flipped.npy)",
             fontsize=12, fontweight="bold", y=1.03)
save(fig, "f17_flip_straight_vs_flipped.png",
     "Slide 17. Straight and flipped descriptors for the ten target centres, from the "
     "shipped files. Median cosine similarity %.2f, so the flipped descriptor is a "
     "genuinely different vector, not -1 times the straight one." % np.median(cos))

# ---------------------------------------------------------------- fig 12
mdm2 = read_pdb_atoms(P("source_pdbs", "MDM2_Q00987.pdb"))
ca = mdm2["name"] == "CA"
resi, plddt = mdm2["resi"][ca], mdm2["bfactor"][ca]
fig, ax = plt.subplots(figsize=(9.2, 3.6))
ax.fill_between(resi, 0, plddt, color=GREY, alpha=0.35, lw=0)
ax.plot(resi, plddt, color=DARK, lw=1.0)
ax.axhline(70, color=AMBER, ls="--", lw=1.2, label="pLDDT 70 (trim below this)")
ax.axvspan(25, 109, color=ACCENT, alpha=0.18, lw=0,
           label="25-109: the p53-binding domain")
ax.axvspan(197, 205, color=WARN, alpha=0.30, lw=0,
           label="197-205: sits in the binding cleft")
ax.set_xlabel("MDM2 residue (full-length AlphaFold model, %d residues)" % resi.max())
ax.set_ylabel("pLDDT (B-factor column)")
ax.set_ylim(0, 100); ax.set_xlim(resi.min(), resi.max())
ax.legend(fontsize=8, loc="upper right", ncol=1)
ax.set_title("Why the control fails, in one plot: the clashing stretch is low-confidence "
             "and outside the domain")
lo = plddt[(resi >= 197) & (resi <= 205)]
dom = plddt[(resi >= 25) & (resi <= 109)]
save(fig, "f12_mdm2_plddt.png",
     "Slide 12 / Slide 27. Real pLDDT from source_pdbs/MDM2_Q00987.pdb: mean %.1f over "
     "residues 197-205 versus %.1f over the binding domain 25-109, %d residues total."
     % (lo.mean(), dom.mean(), resi.max()))

# ---------------------------------------------------------------- fig 12b
import csv
idmap = list(csv.DictReader(open(P("id_map.csv"))))
names = [r["protein"] for r in idmap]
nv = [int(r["n_vertices"]) for r in idmap]
order = np.argsort(nv)
fig, ax = plt.subplots(figsize=(7.4, 3.6))
cols = [WARN if names[i] == "MDM2" else MASIF for i in order]
ax.barh([names[i] for i in order], [nv[i] for i in order], color=cols)
for y, i in enumerate(order):
    ax.text(nv[i] + 250, y, "{:,}".format(nv[i]), va="center", fontsize=8)
ax.set_xlabel("surface vertices")
ax.set_xlim(0, max(nv) * 1.18)
ax.set_title("The library is nine proteins (MDM2 = positive control, in red)")
save(fig, "f12b_library_sizes.png",
     "Slide 12 / Slide 6. Real vertex counts from id_map.csv: %d to %d vertices across "
     "the nine binders; the target has %d." % (min(nv), max(nv), len(X)))

# ---------------------------------------------------------------- fig 18
rows = list(csv.DictReader(open(P("shortlist.csv"))))
sl = [(r["binder_id"], float(r["descriptor_distance"])) for r in rows]
sl.sort(key=lambda t: t[1])
lab = [t[0].replace("Q00987", "").replace("O15151", "").replace("P27694", "")
          .replace("P26447", "").replace("P04271", "").replace("P32776", "")
          .replace("P09429", "").replace("Q16594", "").replace("Q969V5", "") for t, _ in
       [(t[0], 0) for t in sl]]
fig, ax = plt.subplots(figsize=(7.6, 3.8))
cols = [WARN if "MDM2" in t[0] else MASIF for t in sl]
ax.bar(lab, [t[1] for t in sl], color=cols)
for i, t in enumerate(sl):
    ax.text(i, t[1] + 0.004, "%.3f" % t[1], ha="center", fontsize=8)
ax.set_ylabel("best descriptor distance (lower = better)")
ax.set_ylim(min(t[1] for t in sl) - 0.05, max(t[1] for t in sl) + 0.05)
mdm2_rank = [i for i, t in enumerate(sl) if "MDM2" in t[0]][0] + 1
ax.set_title("Phase 3 on fingerprints alone: MDM2 is %d of 9" % mdm2_rank)
plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
save(fig, "f18_phase3_shortlist.png",
     "Slide 18. Real best descriptor distance per binder from shortlist.csv. MDM2 lands "
     "%d of 9 at %.3f, against %.3f for the best scaffold."
     % (mdm2_rank, dict(sl)["MDM2Q00987"], sl[0][1]))

# ---------------------------------------------------------------- fig 18b
pairs = list(csv.DictReader(open(P("search_pairs_1YCR_A.csv"))))
pd_ = np.array([float(r["distance"]) for r in pairs])
pid = np.array([r["scaffold_id"] for r in pairs])
fig, ax = plt.subplots(figsize=(8.0, 3.8))
ax.hist(pd_, bins=50, color=GREY, alpha=0.7, label="all %d shortlisted pairs" % len(pd_))
m = pd_[pid == "MDM2Q00987"]
if len(m):
    ax.hist(m, bins=50, color=WARN, alpha=0.9, label="MDM2 pairs (%d)" % len(m))
ax.axvline(1.102, color=ACCENT, ls="--", lw=1.6,
           label="truly facing patches: 1.102\n(rank 9 of 1,016,720 pairs)")
ax.set_xlabel("descriptor distance to the inverted target")
ax.set_ylabel("patch pairs")
ax.legend(fontsize=8)
ax.set_title("Stage 1 is not the problem: the true patch pair is near the very top")
save(fig, "f26_descriptor_distances.png",
     "Slide 26 / Slide 18. The real 1,500-pair shortlist from search_pairs_1YCR_A.csv, "
     "with the diagnosed true-interface distance of 1.102 marked.")

# ---------------------------------------------------------------- fig 22
fig, ax = plt.subplots(1, 2, figsize=(9.6, 4.3))
tri_shade(ax[0], X, F, vals=tgt["iface"], cmap="Greys", vmin=0, vmax=1)
ax[0].set_title("p1_iface_labels: every vertex is %g\nno partner, so no ground truth"
                % float(np.unique(tgt["iface"])[0]))
tri_shade(ax[1], X, F, alpha=0.8)
ax[1].scatter(X[TARGET_CENTERS, 0], X[TARGET_CENTERS, 1], s=110, c=ACCENT,
              edgecolors="white", linewidths=0.8, zorder=8)
for v in TARGET_CENTERS:
    ax[1].annotate(str(v), X[v, :2], fontsize=7, color=DARK,
                   xytext=(4, 4), textcoords="offset points")
ax[1].set_title("the ten substituted centres\nPhase 3's best distinct target vertices")
fig.suptitle("Slide 22: where to bind is a judgement call", fontsize=12,
             fontweight="bold", y=1.02)
save(fig, "f22_target_centres.png",
     "Slide 22. Left: the shipped interface labels really are uniformly zero. Right: the "
     "ten Phase 3 vertices (583, 48, 475, 412, 3, 347, 567, 85, 122, 318) used instead.")

# ---------------------------------------------------------------- fig 11
ref = read_pdb_atoms(P("reference", "1YCR_real.pdb"))
pred = read_pdb_atoms(P("phase1_predicted", "1YCR_peptide_predicted.pdb"))
pep = (ref["chain"] == "B") & (ref["name"] == "CA")
pca = pred["name"] == "CA"
A, B = pred["xyz"][pca], ref["xyz"][pep]
n = min(len(A), len(B))
best = None
for off in range(abs(len(A) - len(B)) + 1):
    a = A[off:off + n] if len(A) >= len(B) else A[:n]
    b = B[:n] if len(A) >= len(B) else B[off:off + n]
    R, t, r = kabsch(a, b)
    if best is None or r < best[0]:
        best = (r, off, (R @ a.T).T + t, b)
rmsd, off, moved, bmatch = best
fig, ax = plt.subplots(figsize=(5.6, 4.6))
ax.plot(bmatch[:, 0], bmatch[:, 1], "-o", color=DARK, ms=5, lw=1.8,
        label="crystal p53 peptide (1YCR chain B)")
ax.plot(moved[:, 0], moved[:, 1], "-o", color=ACCENT, ms=5, lw=1.8,
        label="ESMFold prediction, superposed")
ax.set_aspect("equal"); ax.axis("off")
ax.legend(fontsize=8, loc="lower center")
ax.set_title("Phase 1 output against the crystal peptide\nCA RMSD %.2f A over %d residues "
             "= the error floor" % (rmsd, n))
save(fig, "f11_predicted_vs_crystal_peptide.png",
     "Slide 11 / Slide 25. Recomputed here by Kabsch superposition: CA RMSD %.2f A over "
     "%d matched residues (the write-up's figure is 2.67 A)." % (rmsd, n))

# ---------------------------------------------------------------- fig 27
# superpose the full-length MDM2 model onto the crystal MDM2 chain, by CA of
# residues both share, then measure how close the model comes to the crystal peptide.
cry = (ref["chain"] == "A") & (ref["name"] == "CA")
cry_resi, cry_xyz = ref["resi"][cry], ref["xyz"][cry]
mod_resi, mod_xyz = mdm2["resi"][ca], mdm2["xyz"][ca]
shared = np.intersect1d(cry_resi, mod_resi)
Rm, tm, rms_dom = kabsch(mod_xyz[np.isin(mod_resi, shared)],
                         cry_xyz[np.isin(cry_resi, shared)])
mall = (Rm @ mdm2["xyz"].T).T + tm
pep_heavy = (ref["chain"] == "B") & (ref["element"] != "H")
pxyz = ref["xyz"][pep_heavy]
heavy_m = mdm2["element"] != "H"
D = np.linalg.norm(mall[heavy_m][:, None, :] - pxyz[None, :, :], axis=2)
n_clash = int((D < 2.0).sum())
atom_resi = mdm2["resi"][heavy_m]
permin = {}
for r in np.unique(atom_resi):
    permin[int(r)] = float(D[atom_resi == r].min())
clashing = sorted([r for r, d in permin.items() if d < 2.0])
rr = np.array(sorted(permin)); dd = np.array([permin[int(r)] for r in rr])
fig, ax = plt.subplots(figsize=(9.2, 3.6))
ax.plot(rr, dd, color=DARK, lw=0.9)
ax.axhline(2.0, color=WARN, ls="--", lw=1.3, label="2 A clash threshold")
ax.axvspan(25, 109, color=ACCENT, alpha=0.15, lw=0, label="binding domain 25-109")
bad = dd < 2.0
def runs(v):
    out, start = [], v[0]
    for a, b in zip(v, v[1:] + [None]):
        if b is None or b != a + 1:
            out.append("%d" % start if start == a else "%d-%d" % (start, a)); start = b
    return ", ".join(out)
clash_label = runs(clashing) if clashing else "none"
ax.scatter(rr[bad], dd[bad], s=26, color=WARN, zorder=5,
           label="clashing residues: %s" % clash_label)
ax.set_yscale("log")
ax.set_xlabel("MDM2 residue")
ax.set_ylabel("closest distance to the crystal peptide (A, log)")
ax.legend(fontsize=8)
ax.set_title("With the peptide where the crystal puts it, %d model atom pairs fall "
             "within 2 A" % n_clash)
save(fig, "f27_clash_analysis.png",
     "Slide 27. Recomputed here: the full-length model superposed on the crystal MDM2 "
     "chain over %d shared CA (domain RMSD %.2f A); %d heavy-atom pairs come within 2 A "
     "of the crystal peptide, clashing residues %s. The write-up reports 67 pairs at "
     "197-205; the count differs because that run superposed through the predicted "
     "peptide into Phase 4's frame and this one superposes the model's own 25-109 onto "
     "the crystal chain, but the same disordered stretch is implicated either way."
     % (len(shared), rms_dom, n_clash, clash_label))

# surface view of the blocked cleft
fig, ax = plt.subplots(figsize=(5.8, 4.8))
m2 = read_ply(SURF("MDM2Q00987_A"))
mx = (Rm @ m2["xyz"].T).T + tm
keep = np.linalg.norm(mx - pxyz.mean(0), axis=1) < 26
fsel = m2["_faces"][keep[m2["_faces"]].all(1)]
remap = -np.ones(len(mx), int); remap[np.where(keep)[0]] = np.arange(keep.sum())
tri_shade(ax, mx[keep], remap[fsel], alpha=0.95)
ax.scatter(pxyz[:, 0], pxyz[:, 1], s=22, c=ACCENT, zorder=7, label="crystal p53 peptide")
clash_at = mall[heavy_m][(D < 2.0).any(1)]
if len(clash_at):
    ax.scatter(clash_at[:, 0], clash_at[:, 1], s=34, c=WARN, zorder=8,
               label="model atoms within 2 A (%d)" % len(clash_at))
ax.legend(fontsize=8, loc="lower center")
ax.set_title("The surface Phase 4 was given, at the true site")
save(fig, "f27b_blocked_cleft.png",
     "Slide 27. The real MDM2 surface mesh moved into the crystal frame, with the crystal "
     "peptide and the clashing model atoms on top: the cleft is occupied, so MSMS never "
     "traced an open pocket there.")

# ---------------------------------------------------------------- fig 24 + 25
fig, ax = plt.subplots(figsize=(7.6, 3.8))
nm = [b[0] for b in BINDERS][::-1]
sc = [b[2] for b in BINDERS][::-1]
cols = [WARN if n == "MDM2" else (AMBER if n == "MDM4" else MASIF) for n in nm]
ax.barh(nm, sc, color=cols)
for i, v in enumerate(sc):
    ax.text(v + 0.012, i, "%.3f" % v, va="center", fontsize=8)
ax.set_xlim(0, 0.80)
ax.set_xlabel("best Phase 4 CNN score per binder")
ax.set_title("MDM2 (red) 3rd of 9; MDM4 (amber), also a real p53 binder, 6th")
save(fig, "f24_phase4_scores.png",
     "Slide 24. The Phase 4 ranking as recorded in PHASE4_RESULTS_1YCR.md.")

fig, ax = plt.subplots(figsize=(8.6, 2.5))
ax.axvspan(0, 5, color="#2da44e", alpha=0.18, lw=0)
ax.text(2.5, 0.62, "MaSIF calls a mode\nfound below 5 A", ha="center", fontsize=8,
        color="#1a7f37")
for x, lab, col in [(2.67, "2.67 A\nprediction vs crystal\n(error floor)", ACCENT),
                    (14.2, "14.2 A\nclosest of 1,000\n(rank 251, score 0.015)", AMBER),
                    (30.1, "30.1 A\nbest-scoring MDM2 pose\n(rank 5, score 0.407)", WARN)]:
    ax.plot([x, x], [0, 0.32], color=col, lw=2.4)
    ax.scatter([x], [0.32], s=60, color=col, zorder=5)
    ax.text(x, 0.40, lab, ha="center", fontsize=8, color=col)
ax.set_xlim(0, 34); ax.set_ylim(0, 1.0)
ax.set_yticks([]); ax.set_xlabel("interface RMSD to the crystal binding mode (A)")
for s in ("left", "right", "top"):
    ax.spines[s].set_visible(False)
ax.set_title("The positive control, on one axis")
save(fig, "f25_control_rmsd_axis.png",
     "Slide 25. The three control numbers from PHASE4_RESULTS_1YCR.md against MaSIF's "
     "own 5 A threshold.")

json.dump(notes, open(os.path.join(OUT, "figure_notes.json"), "w"), indent=1)
print("\n--- all figures in", OUT)
