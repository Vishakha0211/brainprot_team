# Napkin AI prompt — bio pipeline deck (Phase 1 → Phase 4)

Copy everything below the line into Napkin AI as a single prompt.

Upload these images with the prompt. All PNG, 200 dpi, generated from the real pipeline data —
`FIGURES.md` says what each one is and where its numbers come from.

In `figures/`: `f06_atoms_to_mesh.png` (slide 6), `f07_features_on_surface.png` (7 and 14),
`f08_geodesic_patch.png` (8 and 20), `f09_descriptor_matrix.png` (9),
`f11_predicted_vs_crystal_peptide.png` (11), `f12_mdm2_plddt.png` (12 and 27),
`f12b_library_sizes.png` (12), `f17_flip_straight_vs_flipped.png` (17),
`f18_phase3_shortlist.png` (18), `f22_target_centres.png` (22), `f24_phase4_scores.png` (24),
`f25_control_rmsd_axis.png` (25), `f26_descriptor_distances.png` (26),
`f27_clash_analysis.png` (27), `f27b_blocked_cleft.png` (27).

Already in the project: `fig2_best_score_per_binder.png`, `fig3_phase3_vs_phase4_ranking.png`,
`fig4_control_failure.png`, `fig6_placement_vs_crystal.png`.

Where a slide has an uploaded image, the "Visual:" line becomes the caption and the layout around
that image, not a drawing instruction.

---

You are building a detailed, visual-first scientific presentation deck. Use the content below exactly as given — every number, name and claim is real and verified, so do not invent, round away, embellish or "improve" any result. Where a slide says a result is negative or a control failed, keep it negative; the honesty of this deck is the point.

**Deck title:** Computational discovery of a capture ligand for a phosphopeptide biomarker — Phases 1 to 4
**Subtitle:** A faithful port of MaSIF-search wired into a five-phase discovery pipeline, and what its first positive control actually showed
**Audience:** a scientific review / viva panel: they know molecular biology but not this codebase.
**Length:** 32 slides.
**Tone:** precise, plain-English, no marketing language. Prefer diagrams over paragraphs. Every slide: a short headline that states the finding, at most 5 bullets of about 12 words each, and one visual. Put long detail in speaker notes, not on the slide.
**Images:** images have been uploaded with this prompt, named `f06_...` to `f27b_...` and `fig2_...` to `fig6_...`. Each filename's number is the slide it belongs on. Place the uploaded image on that slide and treat the slide's "Visual:" line as its caption and surrounding layout. Only draw a diagram yourself where a slide has no uploaded image.

**Visual style:** clean scientific, light background, one accent colour for "our work" and a second, clearly different colour for "reused from MaSIF". Use a consistent red/amber for anything that is a caveat or a failure. Use real diagram types — flowcharts, pipeline chains, before/after pairs, comparison tables, annotated 3D-ish schematics — not stock photos.

---

### Section 1 — Motivation and framing (slides 1–5)

**Slide 1 — Title slide.**
Title, subtitle, and a single horizontal 5-stage pipeline chevron across the bottom: Phase 1 Predict → Phase 2 Surface → Phase 3 Fingerprint search → Phase 4 Align & rescore → Phase 5 Docking (greyed out, labelled "not built"). Stages 1–4 in the accent colour, stage 5 grey.

**Slide 2 — The clinical problem.**
Headline: "A biomarker only means something if it carries a phosphate."
- A protein fragment in blood reveals a disease — only when phosphorylated.
- The unphosphorylated fragment means nothing, and the two are nearly identical.
- A blood test needs a molecule that catches one and ignores the other.
- That molecule is the capture ligand; finding it is the whole project.
Visual: two near-identical peptide cartoons side by side, one with a small highlighted phosphate group (PO₄, strong negative charge); a "must discriminate" arrow between them.

**Slide 3 — Why compute instead of screen.**
Headline: "Lab screening costs weeks per candidate; we narrow thousands to five first."
- Making and assaying each candidate takes weeks and real money.
- The computer's job is triage, not proof: thousands → about five.
- The lab then makes only those five.
Visual: a funnel — wide top "thousands of candidates (in silico)", narrow bottom "≈5 candidates (wet lab)" — with a cost/time annotation on each side.

**Slide 4 — The lock-and-key story mapped onto the five phases.**
- Phase 1: build the lock — predict the peptide's 3D shape from its sequence.
- Phase 2: map the lock — build its surface and describe every spot on it.
- Phase 3: search the key catalogue — fingerprint patches, invert ours, find matches.
- Phase 4: physically try each key in the lock — fit in 3D and score the fit.
- Phase 5: fine-tune the best keys and measure affinity. Not built.
Visual: a lock-and-key metaphor diagram with five labelled stages, each stage paired with its computational equivalent underneath.

**Slide 5 — The one idea the whole project rests on.**
Headline: "Proteins touch with their outsides, so the surface is where everything happens."
- Binding is surface complementarity: bumps into dents, positive onto negative.
- So describe the surface, not the sequence or the interior.
- Complementary means opposite, not similar — this is why we invert the target.
Visual: a jigsaw-style pairing of two surface patches, annotated "bump → dent", "+ → −", "oily → oily".

---

### Section 2 — Background: surfaces, patches, fingerprints (slides 6–9)

**Slide 6 — From atoms to a surface mesh.**
- MSMS rolls a water-sized probe sphere over the molecule; the traced skin is the surface.
- A computer stores that skin as thousands of small triangles: vertices and faces.
- Each vertex also carries a normal — an arrow pointing out of the surface.
- Our target peptide's surface: **592 vertices**. Binder surfaces: **2,395 to 19,327 vertices**.
Visual: three-panel progression — atoms as spheres → rolling probe sphere tracing a skin → low-poly triangular mesh with one normal arrow drawn.

**Slide 7 — Five features per vertex.**
Headline: "Two numbers about shape, three about chemistry, at every point."
- Shape index — bump, dent, ridge or valley.
- Distance-dependent curvature — how sharply it curves over a wider area.
- Hydropathy — does this spot hate or like water.
- Electrostatics — positively or negatively charged (computed with APBS).
- Hydrogen-bond donor / proton acceptor — can it make a sticky bond, and which way.
Visual: a 2×3 icon grid, one tile per feature, with "shape" tiles and "chemistry" tiles colour-coded differently.

**Slide 8 — Patches and geodesic distance.**
- A patch is one vertex plus its neighbours within a radius, measured *across* the surface.
- Geodesic, not straight-line: two points either side of a thin wall are far apart.
- Every vertex gets its own patch, so 592 vertices give 592 overlapping patches.
- Binding sites are regions, not points — the patch is the unit of the whole method.
Visual: a coin laid on a curved mesh capturing the vertices underneath; beside it, a thin-wall diagram contrasting straight-line distance with the path over the surface.

**Slide 9 — A patch as 80 numbers.**
Headline: "A trained network squashes a whole patch into an 80-number fingerprint."
- Hundreds of vertices × five features → 80 numbers that capture what the patch is like.
- Similar patches get similar numbers; comparison becomes Euclidean distance in 80 dimensions.
- Comparing 80 numbers is nearly free, so millions of candidate patches can be screened.
- The network is MaSIF's, pretrained by its authors. We trained nothing.
Visual: funnel/encoder diagram — patch mesh → neural network block → an 80-cell vector strip; beside it two vectors with a short "distance = 1.102" style callout to show how comparison works.

---

### Section 3 — Phase 1: prediction (slides 10–12)

**Slide 10 — Phase 1: what to fold.**
- Test case is **1YCR**: a real crystal structure of a **p53 peptide inside a pocket of MDM2**.
- Chosen deliberately because the true answer is known, so the pipeline can be checked.
- Code downloads the RCSB entry, splits peptide from binder by chain length, reads the sequence.
- `get_sequence_and_ptm` also detects modified residues, so the phosphate is never silently dropped.
- Target peptide is ~13 residues; a phosphoserine is written `SEP`, not `SER`.
Visual: flow diagram — RCSB entry → entity split (short chain = target, long chain = binder) → sequence + PTM list.

**Slide 11 — Phase 1: ESMFold prediction.**
- The peptide sequence, modifications included, is folded by **ESMFold** over an API.
- Output is a PDB file: our peptide as 3D coordinates. That is Phase 1 finished.
- File: `phase1_predicted/1YCR_peptide_predicted.pdb`.
- Caveat to carry forward: a short peptide is floppy; this is one plausible snapshot, not "the" shape.
Visual: sequence letters flowing into an "ESMFold" box and out as a small 3D peptide ribbon; a red caveat badge "one snapshot of a flexible peptide".

**Slide 12 — Phase 1: the binder library, and where the project's biggest weakness is born.**
- Ten candidate human proteins fetched from the AlphaFold database, plus **MDM2 (Q00987)** as the positive control.
- p300 and CBP failed to build surfaces, leaving a library of **nine proteins**.
- Library: MDM4 O15151, MUL1 Q969V5, RPA70 P27694, S100A4 P26447, S100B P04271, TFB1 P32776, HMGB1 P09429, TAF9 Q16594, and MDM2 Q00987.
- These are **full-length, untrimmed** models. Real proteins have floppy tails; AlphaFold places them arbitrarily.
- For MDM2 the tail lies across the pocket the peptide should occupy — a lock with a sock stuffed in it.
Visual: left, a grid of nine protein thumbnails with MDM2 badged "positive control" and p300/CBP crossed out; right, a schematic of a binding cleft with a disordered tail lying across it, flagged in red and labelled "foreshadows the Phase 4 failure".

---

### Section 4 — Phase 2: surface and features (slides 13–15)

**Slide 13 — Phase 2 overview, and why everything runs in Docker.**
- Every MaSIF step runs inside the `pablogainza/masif:latest` image — the image carries the code.
- Four steps: protonate → build surface → compute features → extract patches.
- Docker is **not installed on the current machine**, so Phases 1–3 cannot be re-run here.
- They were run elsewhere; `phase2_3_export/` is the preserved result and Phase 4's input.
Visual: a four-box chain inside a drawn container boundary labelled "Docker image", with a red padlock icon and the note "cannot re-run locally".

**Slide 14 — Phase 2: putting the chemistry back, phosphate included.**
Headline: "Standard tools, hand-patched so the phosphate survives."
- `reduce` adds missing hydrogens but knows only the 20 standard residues, not `SEP`.
- A hand-written SEP dictionary is supplied, and missing backbone amide hydrogens are placed geometrically.
- `pdb2pqr` also rejects `SEP`: a stand-in residue is swapped in, then the phosphate atoms are patched back with correct charges and radii.
- Oxygen charges are rebalanced so the total comes out exactly right: `oxygen_charge = (total_charge − net) / n_oxygens`.
- Without this the phosphate would be electrically invisible — and detecting it is the entire point.
Visual: a before/after pair of the SEP residue (phosphate greyed out, then restored and glowing negative), with three small tool chips — reduce, pdb2pqr, APBS — each carrying a "patched" tag.

**Slide 15 — Phase 2: surface, features, patches — and one number to remember.**
- MSMS builds the surface; PyMesh regularisation evens out the triangles so measurements are not biased.
- APBS solves the electrostatics; a built-in check confirms the mean charge near the phosphate is more negative than elsewhere.
- MaSIF's `04-masif_precompute.py masif_ppi_search` cuts a **12 Å** patch around every vertex.
- **Only the 12 Å precomputation was run.** `masif_site` (which gives the 9 Å set) was not — this causes real trouble in Phase 4.
Visual: pipeline strip with the four steps; the 12 Å box highlighted in amber with a forward-pointing arrow annotated "Phase 4 needs 9 Å".

---

### Section 5 — Phase 3: fingerprint search (slides 16–18)

**Slide 16 — Phase 3: fingerprints for target and library.**
- MaSIF's pretrained descriptor network runs over every patch: 80 numbers each.
- Done for the target and all nine binders; target descriptors are shape `(592, 80)`.
- The authors trained this on thousands of known protein pairs. We reuse their weights unchanged.
Visual: two stacks of patch icons (target, library) feeding one shared network block, emerging as matrices labelled `(592, 80)` and `(N, 80)`.

**Slide 17 — The inversion: the conceptual heart, and the easiest thing to get wrong.**
- We do not want a surface that resembles the peptide's; we want its **opposite**.
- Invert the target's description: bumps↔dents, charge sign flipped — but leave hydropathy alone, because oily sticks to oily.
- MaSIF does this properly: it flips the *input* features and mirrors the patch geometry, then runs the network, producing `p1_desc_flipped.npy`.
- That file is used as-is. **Do not negate it again** — doing so would undo the whole idea and fail silently.
Visual: a two-branch diagram — "similar (wrong)" branch greyed out, "complementary (right)" branch in the accent colour — plus a red warning callout box carrying the "already flipped" rule.

**Slide 18 — Phase 3 results.**
- For every patch on every binder, Euclidean distance between its 80 numbers and the inverted target's.
- Outputs `shortlist.csv` (nine binders ranked) and `shortlist_patches.csv` (**1,500 patch pairs**).
- The known binder **MDM2 came 5th of 9** on fingerprints alone: present, not winning.
- Scale caveat: the specification describes a massive library of macrocycles and engineered scaffolds; we searched **nine proteins**.
Visual: a ranked bar list of nine binders with MDM2 highlighted at position 5, plus an amber callout "machinery built for the big version, input is tiny — treat as a demonstration".

---

### Section 6 — Phase 4: alignment and rescoring (slides 19–24)

**Slide 19 — Phase 4: what it is and what it runs on.**
- Adapted from MaSIF's own `second_stage_alignment_nn.py` and `alignment_utils_masif_search.py` (LPDI-EPFL, Apache 2.0).
- Runs on plain Python: **no Docker, no TensorFlow** — numpy 2.3.5, scipy 1.18.1, open3d 0.20.0, Python 3.13.
- Three scripts in order: `phase4_prepare_inputs.py` → `phase4_align_rescore.py` → `phase4_positive_control.py`.
- Plus diagnostics: `phase4_probe_true_site.py` and `selftest_synthetic.py`.
Visual: numbered script chain with each box showing reads/writes beneath it, and a side panel listing the runtime environment.

**Slide 20 — Rebuilding what the export left out.**
- The export omits `p1_list_indices.npy` — which vertices belong to which patch.
- `masif_surface.py` recomputes it with MaSIF's own algorithm: Dijkstra over mesh edges, sorted by geodesic distance, closest 100 within 9 Å.
- A real trap handled: networkx **overwrites** duplicate mesh edges, scipy's sparse matrix **sums** them. Every interior edge would have doubled, every patch shrunk, and nothing would have crashed.
- `mesh_edge_graph()` de-duplicates and `check_graph_weights()` tests for exactly that failure.
- Still a caveat: these lists have **never been compared against MaSIF's real output** (needs Docker). Every Phase 4 number rests on them.
Visual: a mesh fragment with one interior edge shared by two triangles, annotated "counted twice → patches too small → silent error", and a green "handled" tick beside a red "unverified" flag.

**Slide 21 — The five stages of one placement.**
- **Shortlist:** per target centre, the K=100 binder patches closest in descriptor space.
- **Cut patches:** 9 Å, up to 100 points, shifted 0.25 Å outward; target normals flipped.
- **RANSAC:** 3-point correspondences; checkers edge 0.9, distance 1.5, normal π/2.
- **ICP:** point-to-plane refinement at 1.0 Å.
- **Score:** pretrained 1D CNN over at most 200 points, on three features — 1/distance (floor 0.5), 1/descriptor distance, normal dot product.
Visual: a five-step horizontal flow with a small schematic per step — two patches apart, then roughly superposed, then tightly fitted, then a score dial reading 0–1.

**Slide 22 — Choosing where to bind: the biggest unforced assumption.**
- MaSIF picks the target centre from `p1_sc_labels.npy`, shape-complementarity labels.
- Those labels exist only because MaSIF's inputs are **chain pairs already bound together** — the answer is in the input.
- A lone predicted peptide has no partner, so that file is never produced and our `p1_iface_labels.npy` are all zeros.
- We substitute Phase 3's ten best distinct target vertices: 583, 48, 475, 412, 3, 347, 567, 85, 122, 318.
- Informed, but a heuristic standing in for ground truth.
Visual: side-by-side comparison — MaSIF's bound complex with labelled interface, versus our lone peptide with an all-zeros label strip and ten candidate vertices marked on its surface.

**Slide 23 — The run.**
- Run 2026-11-28 on the real Phase 2/3 export: target `1YCR_A`, 592 vertices, flipped 80-column descriptors.
- Ten centres × K=100 = **1,000 placements**, in about **four minutes**.
- Outputs `phase4_ranked.csv`, `phase4_transforms.json` (4×4 matrices) and the top 10 poses as PDB files.
- Phase 4 runs end to end on real MaSIF output. The code works.
Visual: a run-summary card — 10 centres, K=100, 1,000 placements, ~4 min, 3 output artefacts — laid out as stat tiles.

**Slide 24 — The ranking.**
Headline: "Phase 4 moves MDM2 from 5th to 3rd — an improvement, not a result."
Build this exact table (best CNN score per binder):
| Binder | Best score | Note |
|---|---|---|
| MUL1 Q969V5 | 0.699 | |
| RPA70 P27694 | 0.601 | |
| **MDM2 Q00987** | **0.407** | the known binder; best placement is rank 5 of 1,000 |
| S100A4 P26447 | 0.350 | |
| TFB1 P32776 | 0.233 | |
| MDM4 O15151 | 0.201 | also a genuine p53 binder, and scores low |
| HMGB1 P09429 | 0.112 | |
| S100B P04271 | 0.099 | |
| TAF9 Q16594 | 0.023 | |
- With nine binders, 3rd of 9 is close to chance.
- MDM4, another real p53 binder, lands 6th — the ranking is not tracking real biology.
Visual: horizontal bar chart of the nine scores, MDM2 and MDM4 highlighted. *(Upload `fig2_best_score_per_binder.png` and `fig3_phase3_vs_phase4_ranking.png` for this slide and the next.)*

---

### Section 7 — Controls and the failure (slides 25–28)

**Slide 25 — The positive control, and what it says.**
Headline: "The control fails, and that is the most important slide in the deck."
- Method: superpose the crystal p53 peptide on the predicted one, move crystal MDM2 into Phase 4's frame, compare every MDM2 placement.
- Predicted-vs-crystal peptide Cα RMSD: **2.67 Å** — the error floor; ESMFold's peptide is not the crystal one.
- MDM2's best-scoring placement (rank 5, score 0.407): **30.1 Å** interface RMSD.
- Closest of all 1,000 placements: rank 251, **14.2 Å**, score 0.015.
- MaSIF counts a mode as found below **5 Å**. Nothing comes close.
Visual: a single horizontal RMSD axis from 0 to 35 Å with a green "found < 5 Å" band at the left and markers at 2.67 (error floor), 14.2 (closest), 30.1 (best-scoring) — the gap carries the whole message. *(Upload `fig4_control_failure.png` and `fig6_placement_vs_crystal.png`.)*

**Slide 26 — Diagnosis, step 1: the descriptors are not the problem.**
- `phase4_probe_true_site.py` asks what score the *correct* placement gets.
- Closest descriptor distance between truly facing patches: **1.102**, which ranks **9th of 1,016,720** (centre, binder vertex) pairs.
- **All ten target centres lie in the true interface.**
- The true patch pair really is shortlisted, and really is aligned.
Visual: a long histogram of 1,016,720 descriptor distances with the true pair's position marked near the extreme left, labelled "rank 9 of 1,016,720".

**Slide 27 — Diagnosis, step 2: the true pose scores zero, and why.**
- Scoring the exact crystal-derived placement gives **0.001 at best** over twelve true interface patches.
- Started from those same true patches, RANSAC + ICP walks **15 to 37 Å** away from the truth.
- Cause: the MDM2 scaffold is the full-length AlphaFold model (**491 residues**); only **25–109** is the p53-binding domain.
- With the peptide placed as in the crystal, **67 MDM2 atom pairs fall within 2 Å of it**, and the clashing residues are **197–205** — a disordered stretch lying in the cleft.
- Of the 40 MDM2 residues contributing surface at the true site, only **23** belong to 25–109. MSMS never saw the open cleft.
Visual: two-panel comparison of the MDM2 model — panel A, domain map of 491 residues with 25–109 highlighted as the binding domain and 197–205 flagged red; panel B, the cleft schematic with the 197–205 loop lying in it and 67 clash contacts marked. Caption: "the true interface is not present on the surface Phase 4 is given".

**Slide 28 — What the failure does and does not mean.**
- It is **not** evidence that MaSIF does not work.
- It is **not** evidence that our port is broken — the scorer matches the original Keras model to **5.7e-8**.
- The stage Phase 4 owns — shortlist, align, rescore — does reach and align the true patch pair.
- It **is** evidence that our inputs are wrong: the binding site was never on the surface.
- No alignment algorithm, faithful or not, can find a site that is not there.
Visual: a three-column verdict panel — Code: verified ✓ / Method: faithful ✓ / Inputs: wrong ✗ — with the failing element in red.

---

### Section 8 — Relationship to MaSIF (slides 29–30)

**Slide 29 — "Is this just MaSIF?"**
Headline: "The surface and fingerprint engine is MaSIF, used faithfully. The pipeline around it is not."
- Reused unchanged, running in Docker: surface generation, the five features with APBS, patch precomputation, the pretrained descriptor network, the descriptor inversion.
- Reused as converted weights: the pretrained second-stage scoring network. **We trained nothing.**
- Reimplemented, with reasons: the scoring network in numpy (verified to 5.7e-8), the patch index lists, the `.ply` reader, the second-stage driver.
- Ours, inheriting none of MaSIF's validation: Phase 1 prediction, phosphate-aware chemistry, the single-target alignment stage, the controls, and Phase 5.
- MaSIF ships three applications — site, ligand, search. We use **MaSIF-search** only; not running MaSIF-site is what costs us the 9 Å patches.
Visual: a layered stack diagram — a MaSIF-coloured core (surfaces, features, descriptors, scoring) wrapped in our-colour layers (prediction in front, phosphate chemistry throughout, docking at the back), with one badge per layer: "reused" / "reimplemented, verified" / "ours, unvalidated".

**Slide 30 — Parameter fidelity, and the one scientific difference that matters.**
Top half — every Phase 4 parameter was checked line by line against MaSIF's source and matches: alignment patches 9 Å / 100 points; descriptor patches 12 Å / 200 points; 0.25 Å outward shift; target normals flipped; RANSAC checkers 0.9 / 1.5 / π/2 with 3 correspondences; point-to-plane ICP at 1.0 Å; 200-point scoring cap; `p1_desc_flipped.npy` as the target descriptor.
Bottom half — the difference that is scientific, not engineering:
| | MaSIF | Ours |
|---|---|---|
| Structure origin | experimentally determined | predicted (ESMFold / AlphaFold) |
| Structure state | chains from complexes already bound | a lone peptide, nine unbound full-length proteins |
| Binding site known? | yes, it is in the input as labels | no — all interface labels are zero |
| Target type | large protein–protein interfaces | a ~13-residue floppy, phosphorylated peptide |
| Library size | thousands of patches | **nine proteins** |
| Modified residues | no notion of `SEP` | hand-patched end to end |
Visual: top, a tick-list of matched parameters in a compact two-column layout; bottom, the two-column comparison table with the "binding site known?" and "structure state" rows emphasised as the rows that sank the control. Note the one deliberate numerical unknown: Open3D replaced `max_validation=500` with a confidence value, assumed 0.999 — the one difference that could shift which pose wins, so runs should be repeated with several seeds. Note also that MaSIF randomly pre-rotates each binder and we do not, which makes our setup *easier* than the original's, not harder.

---

### Section 9 — Limitations and next steps (slides 31–32)

**Slide 31 — Limitations, stated plainly.**
- The 1YCR positive control fails: 14.2 Å at best against a 5 Å threshold.
- The rebuilt patch index lists have never been cross-checked against MaSIF's real output.
- The target binding site is a judgement call; all interface labels are zero.
- The library is nine full-length human proteins, not a screening database.
- The scoring network was trained on protein–protein interfaces; its behaviour on a short phosphopeptide is untested.
- `selftest_synthetic.py` passing proves the code runs, not that the biology is right.
- A short peptide is flexible; one predicted snapshot is treated as "the" shape.
- The specification's 12 Å / 200-point figure for Phase 4 is wrong — 9 Å / 100 is correct; the code is right.
Visual: a severity-ordered list with red/amber/grey chips: "blocks any claim" / "needs verification" / "known assumption".

**Slide 32 — Next steps, in order of expected effect.**
- **1. Trim the scaffolds before building surfaces** — keep the structured domain (MDM2 ≈ 25–109) or drop residues with pLDDT below ~70, then rebuild surfaces, patches and descriptors. Without this, no Phase 4 work can recover the right answer.
- **2. Prepare 1YCR as a pair** (chains A and B) so MaSIF produces `p1_sc_labels.npy` and `p1_iface_labels.npy` — giving the original benchmark's own centre rule and a cleaner crystal-vs-crystal control.
- **3. Export in full and also run `04-masif_precompute.py masif_site`** so the real `p1_list_indices.npy` and the 9 Å lists ship, and the rebuilt lists can finally be checked.
- **4. Only then tune Phase 4** — more centres, larger K, several RANSAC seeds.
- **Blocker on all of 1–3: Docker must be installed.** Phases 1–3 cannot run without it.
- **Then build Phase 5** — docking and affinity estimation, which does not exist yet.
Closing line on the slide: *"A faithful port of MaSIF-search, wired into a discovery pipeline, not yet validated on a real complex. Until the control passes, no claim should be made about how well the pipeline ranks real binders."*
Visual: a dependency diagram with "Install Docker" as the single gate feeding steps 1, 2 and 3, which feed step 4, which feeds Phase 5.

---

**Final instructions to you, the deck generator:** keep every number exactly as written; keep the negative result prominent rather than buried; do not add slides claiming success, impact, market size or future funding; do not replace specific values with vague adjectives; and if a slide's visual cannot be rendered as described, choose a simpler diagram rather than dropping the content.
