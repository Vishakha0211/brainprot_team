# Study and presentation guide: AI-driven capture-ligand discovery pipeline

Written for the person presenting Phases 4 and 5. It explains Phases 1 to 3 well enough to answer questions, then Phases 4 and 5 in detail.
Everything about MaSIF is taken from the `masif-master` code and README in the bio folder. Items marked **(check)** are things I could not confirm from the files.

---

## 0. The one-paragraph story

We want a molecule that grabs one specific peptide (for example a tau fragment, possibly phosphorylated) so it can be fixed on an ELISA plate and used to measure that peptide in blood. Testing thousands of candidate molecules in the lab is too slow, so we search on the computer. Step by step: predict the peptide's 3D shape (Phase 1), describe its surface (Phase 2), find candidate partners whose surface fingerprints match (Phase 3), check in 3D that each one really fits and score the fit (Phase 4), then dock the best few and estimate how strongly they bind (Phase 5).

**Analogy for the whole pipeline:** a lock and key. Phase 1 builds the lock, Phase 2 maps its bumps and charges, Phase 3 looks through a key catalogue for keys whose "profile" matches, Phase 4 physically tries each shortlisted key in the lock and scores the fit, Phase 5 does a careful final fitting and estimates how tightly the key holds.

---

## 1. Phase 1: shape of the target (ESMFold)

- **Input:** amino acid sequence, plus any modified residues (e.g. phosphoserine, written SEP in structure files).
- **What happens:** ESMFold2 predicts the 3D coordinates from the sequence alone. Short peptides are floppy in reality, so this gives one plausible snapshot, not "the" structure.
- **Output:** a PDB file (text list of atoms with x, y, z).
- **Team code:** `import os.py`. It fetches sequences and modification info from RCSB for the benchmark complexes (1YCR: p53 peptide with MDM2; 1YWT: phosphorylated Raf-1 peptide with 14-3-3), runs ESMFold2 and saves PDB files.
- **Likely questions:**
  - *Why a predicted structure?* Most target peptidoforms have no experimental structure.
  - *How do you know it is right?* The benchmark compares predictions with RCSB structures. A confidence score (pLDDT) would be the next check; the current script does not save one.

## 2. Phase 2: the surface and its features (MaSIF preparation)

Proteins interact through their **surfaces**, not their atoms in the middle. MaSIF therefore works on the surface.

1. **Protonate** the structure (add hydrogens, using `reduce`), because charges and hydrogen bonds depend on them.
2. **Triangulate the surface** (MSMS): the surface becomes a mesh of points (vertices) joined by triangles. Then regularise the mesh (PyMesh) so the triangles are even.
3. **Compute features at every vertex:**
   - *Shape:* shape index and distance-dependent curvature (is this point a bump, a saddle or a dip?).
   - *Chemistry:* hydrophobicity (water-loving or water-hating), electrostatics (Poisson-Boltzmann, via APBS/PDB2PQR), and hydrogen-bond propensity.
4. **Cut patches:** around every vertex, take a circular neighbourhood on the surface (radius 12 Å for MaSIF-search, 9 Å for MaSIF-site) and describe each point in the patch by its distance and angle from the centre (polar coordinates measured along the surface).
- **Output:** a `.ply` surface file per molecule plus precomputed patch files (`*_list_indices.npy`, `*_rho_wrt_center.npy`, `*_theta_wrt_center.npy`, `*_input_feat.npy`, `*_mask.npy`).
- **Key fact for questions:** the patch of every vertex is stored. A 12 Å patch is roughly the footprint of a typical contact, which is why matching is done patch by patch.

## 3. Phase 3: fingerprints and fast search (MaSIF-search)

- A **geometric deep-learning network** reads one patch (its features at their polar positions) and outputs a **fingerprint (descriptor)**: a short vector of numbers. It was trained so that patches that touch each other in real complexes get *similar* fingerprints, once one of the two is "flipped" (see below).
- **The flip:** two surfaces that fit together are complementary: a bump meets a dip, a positive charge meets a negative one. So for the target, the network is run on flipped input: curvature, charge and hydrogen-bond features are negated and the angular coordinate is mirrored, while hydrophobicity is left alone because water-loving faces water-loving. **Note:** the docx describes this as "multiply the descriptors by −1 except hydropathy". In the code (`train_ppi_search.py`, `construct_batch_val_test`) the flip is applied to the *input features before the network*, not to the output numbers. Use MaSIF's own script, which writes both `*_desc_straight.npy` and `*_desc_flipped.npy`; do not multiply descriptors by −1 by hand. Worth saying in the presentation as a clarification.
- **Search:** for a chosen patch on the target, compute the Euclidean distance between its flipped fingerprint and the straight fingerprint of every patch of every binder in the library. Small distance = promising match. Keep the best K (about 1,000 to 2,000). This is fast because it is just vector distances (no 3D fitting yet).
- **Why a second stage is needed:** matching fingerprints says the local chemistry and shape look complementary, but not that two patches can actually be placed together in 3D without clashes. That is Phase 4.
- **Pretrained network:** the repo already contains trained weights under `nn_models/sc05/all_feat/model_data/`, so nobody has to train.

**One clarification worth having ready:** the docx says to invert the descriptors by multiplying by -1. In the code the flip happens to the *input features before the network* (`train_ppi_search.py`, `construct_batch_val_test`), which also mirrors the angular coordinate. `compute_descriptors.sh` writes both `p1_desc_straight.npy` and `p1_desc_flipped.npy`, so the right move is to use the flipped file, not to negate numbers by hand. If a professor asks about the inversion, this is the precise answer.

---

## 4. Phase 4 (your part): alignment and rescoring

**Goal:** turn the Phase 3 shortlist (patches that look right) into 3D placements that are checked and ranked.

**Inputs from Phases 2 and 3** (details in the handover note): target surface `.ply`, the flipped target fingerprints, the binders' surfaces and straight fingerprints, and their patch index files.

**Step by step (this is what `phase4_align_rescore.py` does):**
1. **Pick the target patch(es).** Choose where on the peptide to bind (a centre vertex). The original MaSIF benchmark picks it using knowledge of the true partner; for a lone peptide there is no partner, so the script takes centres you choose, or samples several spread over the surface.
2. **Shortlist by fingerprint distance** (repeat of Phase 3, so Phase 4 also works if only fingerprints are delivered).
3. **Build the two patches:** target patch with its normals flipped (so that facing surfaces point at each other), binder patch pushed 0.25 Å outward along normals for better contact. The patches used for the 3D fitting are the **9 Å / 100-point** ones, not the 12 Å ones: MaSIF computes patches twice, and its own second-stage script reads the 9 Å set for both molecules while the 12 Å set feeds the fingerprint network. (Earlier notes in this folder said 12 Å; that was wrong.)
4. **RANSAC (rough 3D alignment):** repeatedly pick 3 points on the binder patch, look up points with similar fingerprints on the target, compute the rigid motion (rotation + shift) that would put them together, and keep it if it passes checks (edge lengths agree within 10%, matched points are close, normals roughly oppose). The best of ~2,000 tries wins. Think of it as trying many random ways of laying the key against the lock using only landmarks that look alike.
5. **ICP (fine alignment):** iteratively nudge the placement to minimise the distance between the two surfaces (point-to-plane version). This tightens the fit.
6. **Score with the 1D CNN:** for each point of the placed binder patch, take three numbers: 1/(distance to nearest target point), 1/(fingerprint distance to that point), and the dot product of the two normals (−1 means perfectly facing). A small network (six 1×1 convolution layers, averaging, dense layers) reads up to 200 points and outputs the probability that this is a true binding placement. Higher is better.
7. **Rank and export:** sort by score, keep the top 10 to 50, save each placement's 4×4 transformation matrix and the binder PDB moved into the target's frame.

**Evidence that the implementation is sound (code level):** the pretrained scorer was re-implemented in numpy and matches the original Keras network to 5.7e-8 on the same weights. On a synthetic test with a known answer, the true complementary binder ranked first with score 1.000, the hidden rigid motion was recovered to 0.67 Å, and random decoys scored at most 0.021. This tests the code, not the biology.

**What happened on the real data (2026-11-28; full numbers in `phase4/PHASE4_RESULTS_1YCR.md`):** Phase 4 was run on the real Phase 2/3 output (`phase2_3_export/`): 1,000 placements of 9 binders on the predicted p53 peptide. MDM2, the known binder, moves from 5th of 9 in Phase 3 to 3rd of 9 in Phase 4 — but **no placement reproduces the crystal binding mode** (closest 14.2 Å interface RMSD, where MaSIF counts under 5 Å as found). The reason was traced rather than guessed: the binder library uses **untrimmed full-length AlphaFold models**, and in MDM2's model a disordered stretch (residues 197-205) sits inside the p53-binding cleft, so the real interface is not present on the surface MaSIF built. The fix is in Phases 1-3: trim the scaffolds to their structured domains and rebuild the surfaces, then repeat the control. Say this plainly if asked; it is a result about the inputs, not a bug in the alignment stage.

**What the outputs mean and how to explain limits honestly:**
- The score is a *relative* ranking signal for shape/chemical complementarity, not a binding energy. That is why Phase 5 exists.
- RANSAC is random: fix the seed and repeat runs to see stability.
- The network was trained on protein-protein interfaces. How well it ranks small peptides and phosphorylated residues is untested; say so.
- The original benchmark reports where the true partner ranked. With no known partner, there is no accuracy number from this stage alone. A sanity check on a known complex (such as 1YCR) is the way to show the stage works.

## 5. Phase 5 (your part): docking and refinement

See `Phase5_docking_plan.md` for the full plan. In one paragraph: the professor asked for **CB-Dock2** (https://cadd.labshare.cn/cb-dock2/), a free web server for protein-ligand blind docking. It finds cavities on the receptor surface with CurPocket, docks into the top 5 of them with AutoDock Vina, and also tries template-based docking (FitDock). Because it cannot be restrained to a chosen site, Phase 5 is no longer "refine the Phase 4 pose" but "dock independently, then check whether CB-Dock2 lands where Phase 4 predicted". For protein binders the roles are reversed relative to Phases 1 to 4: the binder protein is the receptor and the target peptide is the ligand, because a short peptide has no cavity to dock into. Three caveats to have ready: peptides are near Vina's torsion limit, Vina has no explicit electrostatics term so a phosphate-driven interaction may be under-scored, and the receptor is held rigid. The team's earlier LightDock runs on 1YCR and 1YWT stay as prior work.

---

## 6. Glossary for the talk

| Term | Plain meaning |
|---|---|
| PDB file | text file of atom coordinates |
| Peptidoform | one specific modified version of a peptide |
| Surface mesh | the molecule's outer skin as triangles |
| Vertex | one point of that skin |
| Patch | circular neighbourhood of a vertex, 12 Å radius |
| Descriptor / fingerprint | vector of numbers summarising a patch |
| Flip | negate shape/charge features so a surface is compared with its partner |
| RANSAC | random-sample consensus: robust rough alignment |
| ICP | iterative closest point: fine alignment |
| Normal | arrow pointing straight out of the surface |
| Docking | simulating how two molecules fit and how strongly |
| RMSD | average distance between two placements, in Å; under about 2 to 3 Å is "close" |

## 7. Likely questions and short answers

- *Why not just dock everything?* Docking is slow; Phases 2 to 3 reduce thousands to a short list first.
- *Why use MaSIF and not train our own?* It is pretrained, published, and its workflow covers the steps our pipeline needs.
- *What is new in our work compared with MaSIF?* The ESMFold front end, handling of modified residues, the custom binder library, a single-peptide workflow, and docking validation.
- *How do you know the pipeline works?* By benchmarking against complexes with known structures (1YCR, 1YWT). The 1YCR benchmark has now been run through Phase 4 and **it does not yet pass**: the known binder ranks 3rd of 9 but the crystal binding mode is not recovered, because the library's full-length AlphaFold scaffolds have disordered regions in the binding cleft. Trimming the scaffolds and repeating the benchmark is the next step.
- *What are the weak points?* Predicted rather than experimental peptide structures; a network trained on protein-protein contacts; phosphorylated residues possibly not handled by the surface-charge tools.
