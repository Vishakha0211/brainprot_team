# AI-driven capture-ligand discovery: full pipeline explained

A study and presentation document. Everything stated about the MaSIF code was read from
`masif-master` in the bio folder; exact file and parameter names are quoted so you can check them.
Statements marked **(verify)** are things I could not confirm from the files in the folder and
which you should check before putting them in a report.

---

# Part I — The big picture

## 1.1 The problem in one sentence

We want to detect one *specific molecular form* of a peptide in a blood sample, and to do that we
need a molecule that grabs that peptide and nothing else.

## 1.2 Why that is hard

A blood sample is a soup of tens of thousands of different proteins and peptide fragments. A
diagnostic test (an ELISA plate) works by having something stuck to the plate that catches only
the molecule you care about. That something is the **capture ligand**.

The difficulty is specificity. Take tau, the protein associated with Alzheimer's disease. Tau in
blood exists in many forms: full-length, fragments of different lengths, and crucially with
different chemical modifications attached — most importantly **phosphate groups** on particular
residues. A specific pattern of phosphorylation may be the actual disease signal. But all these
forms share almost the same amino acid sequence. An antibody raised against "tau" will catch all
of them indiscriminately, and so tells you nothing about which form was there.

So the real target is not a protein, it is a **peptidoform**: a specific short peptide *with a
specific modification state*. We need a capture molecule that can tell `RLSYSTP` from
`RLSY(phospho-S)TP`.

## 1.3 Why we do this on a computer

Finding such a molecule experimentally means making and testing thousands of candidates. Each
one costs money and weeks. The pipeline's job is to narrow "thousands of candidates" down to
"these five, make them first". It does not replace the lab; it changes what the lab spends its
time on.

## 1.4 What the pipeline actually produces

The end product of Phase 5 is a short ranked list of candidate binder molecules, each with:

- a predicted 3D structure of it bound to your target peptide,
- a predicted binding strength,
- the specific contacts it makes.

A chemist then synthesises the top one or two, coats them onto an ELISA plate, and tests whether
they really catch the peptidoform from blood. **That experiment is the only real answer.**
Everything in this pipeline is a prediction that reduces how many experiments you must run.

## 1.5 The core scientific idea: surfaces, not sequences

Two molecules stick together because their **surfaces** fit. Not their sequences, not their
interiors — the outer skin where they touch. A good interface has:

- **Complementary shape.** A bump on one side meets a dip on the other.
- **Complementary chemistry.** Positive charge meets negative charge. Water-hating patches meet
  water-hating patches (because both would rather touch each other than water).

This is the lock-and-key picture, and it is the single idea the whole pipeline is built on. Every
phase is one step of: build the lock, describe the lock's surface, search a catalogue for keys
with a matching surface profile, try them physically, and measure how well the best ones hold.

```
                    THE PIPELINE AT A GLANCE

  Phase 1   sequence  ──ESMFold──▶  3D structure of target peptide
            "RLSYpSTP"                   (a PDB file)
                                            │
  Phase 2                                   ▼
            ──MSMS + APBS──▶  surface mesh with shape + chemistry
                              at every point, cut into 12 Å patches
                                            │
  Phase 3                                   ▼
            ──MaSIF-search CNN──▶  an 80-number "fingerprint" per patch;
                                   target's fingerprint INVERTED;
                                   compare to a library of binder fingerprints
                                   by plain distance → shortlist ~1,000–2,000
                                            │
  Phase 4                                   ▼
            ──RANSAC + ICP──▶  actually place each shortlisted binder in 3D
            ──scoring CNN──▶   score the placement → top 10–50
                                            │
  Phase 5                                   ▼
            ──docking + refinement──▶  binding energies + final complexes
                                            │
                                            ▼
                                   synthesise, coat on ELISA plate,
                                        test on blood
```

**Why the funnel shape matters.** Each stage is slower and more accurate than the one before.
Fingerprint comparison (Phase 3) is a vector distance — microseconds, so it can look at millions
of patches. Docking (Phase 5) takes minutes to hours per pair. If you tried to dock everything you
would never finish; if you only did fingerprint matching you would get garbage. The funnel exists
because no single method is both fast and accurate.

---

# Part II — Each phase in depth

## Phase 1: predicting the target's 3D shape (ESMFold)

### Purpose
Turn a sequence of letters into actual 3D coordinates, because everything downstream is geometry.

### Input / output
- **In:** the peptide's amino acid sequence, plus which residues carry modifications.
- **Out:** a PDB file — a text file listing every atom and its x, y, z position.

### What ESMFold does
ESM-2 is a large language model trained on hundreds of millions of protein sequences. It learned
statistical patterns of which residues co-occur and co-vary, which turns out to encode structural
information. ESMFold puts a structure-prediction head on top of that, mapping the model's internal
representation directly to 3D coordinates. Unlike AlphaFold2 it needs **no multiple sequence
alignment**, which makes it much faster — seconds instead of minutes — and means it works on
sequences with no known relatives.

The team's code uses **ESMFold2** through a hosted API (`esmfold2-fast-2026-05` on biohub.ai,
needing `ESM_API_KEY`), and crucially passes modified residues explicitly as `Modification`
objects with a CCD code (`SEP` phosphoserine, `TPO` phosphothreonine, `PTR` phosphotyrosine).
That is an **all-atom** prediction including the phosphate group.

### Why this step is necessary
Most target peptidoforms have never been crystallised. There is no experimental structure of
"tau fragment 181–190 phosphorylated at T181". Without prediction there is nothing to work with.

### What breaks without it
Everything. Phase 2 needs a PDB file as input.

### The honest weakness — important, and worth volunteering in a presentation
Short peptides are often **intrinsically disordered** in isolation. They do not have one structure;
they wiggle through many. ESMFold returns one confident-looking snapshot regardless. Worse, many of
these peptides only adopt a defined shape *when already bound* to a partner — the binding event
itself orders them. So the structure you predict for the free peptide may not be the shape the
peptide has when captured.

This is the single biggest scientific caveat in the whole pipeline. Mitigations:
- Record the **pLDDT confidence score**. Low pLDDT (below ~70, and short peptides often score far
  lower) is a warning that the conformation is unreliable. The current Phase 1 script does not save
  this — **worth adding**.
- Generate an **ensemble** of several conformations rather than one, and run the pipeline on each.
- Where an experimental structure exists, use it. This is exactly what the benchmark does.

### What the team actually built
`import os.py`. It pulls the peptide sequence and modification information from RCSB for benchmark
complexes, runs ESMFold2, saves `.cif` and `.pdb`, and also downloads the experimental complex and
the AlphaFold model of the binder for comparison. Note: it currently works only from PDB IDs, not
from a raw typed sequence, and line 511 has a `_name_`/`_main_` typo that stops it running.

---

## Phase 2: describing the surface (MaSIF data preparation)

This is the step people underestimate. It is not "make a picture of the molecule". It is
converting atoms into a quantitative description of the molecule's touchable outer skin.

### Step 2a — Protonation (`reduce`)
PDB files from crystallography usually have **no hydrogen atoms**, because X-rays barely see them.
But hydrogens determine where charge sits and where hydrogen bonds can form. `reduce` adds them in
chemically sensible positions.

*Without this:* electrostatics and hydrogen-bond features would be wrong, and the surface itself
would be slightly the wrong size.

### Step 2b — Surface triangulation (MSMS)
MSMS computes the **solvent-excluded surface**: roll a water-sized sphere (1.5 Å radius) over the
molecule and trace where its centre cannot reach. That boundary is the surface a partner molecule
can actually touch. It comes out as a mesh — a few thousand points (**vertices**) joined into
triangles.

Why solvent-excluded rather than just "the atoms"? Because a partner molecule cannot reach into
crevices narrower than a water molecule. The relevant surface is the one that is physically
accessible.

### Step 2c — Mesh regularisation (PyMesh)
MSMS output has uneven triangles. MaSIF resamples to roughly uniform spacing
(`masif_opts["mesh_res"] = 1.0`, so about 1 Å between points). This matters because the neural
network assumes points are evenly distributed; uneven sampling would bias its view of a patch.

### Step 2d — Five features per vertex
This is the heart of Phase 2. Each surface point gets five numbers
(`masif_opts` has `use_hbond`, `use_hphob`, `use_apbs` all `True`, and `feat_mask = [1.0]*5`):

| # | Feature | What it captures | Computed by |
|---|---|---|---|
| 1 | **Shape index** | is this point convex, flat or concave | geometry of the mesh |
| 2 | **Distance-dependent curvature** | how sharply it curves, over a distance scale | geometry of the mesh |
| 3 | **Hydropathy** | does this region prefer oil or water (per residue, Kyte–Doolittle scale) | `computeHydrophobicity` |
| 4 | **Poisson–Boltzmann electrostatics** | the local electric potential, accounting for water screening and salt | PDB2PQR + APBS |
| 5 | **Hydrogen-bond propensity** (free electrons / protons) | can this point donate or accept a hydrogen bond | `computeCharges` |

Features 1–2 are shape, 3–5 are chemistry. Together they are a reasonable summary of *everything
that determines whether another molecule wants to sit here*.

The electrostatics step is worth understanding: the Poisson–Boltzmann equation accounts for the
fact that water and dissolved salt **screen** charges. A charge in water has much shorter reach
than the same charge in vacuum. Getting that right is why APBS is needed rather than just summing
Coulomb terms.

### Step 2e — Patch decomposition
Interfaces are local. Two proteins touch over a region roughly 10–15 Å across, not over their
whole surfaces. So MaSIF cuts the surface into **overlapping circular patches**: around *every*
vertex, take all surface points within 12 Å **measured along the surface** (`masif_opts["radius"]
= 12.0`; MaSIF-site uses 9 Å).

"Along the surface" — geodesic distance — not straight-line distance. This matters: two points on
opposite sides of a thin protruding loop are close in space but far apart over the surface, and a
partner molecule experiences the surface route, not the shortcut.

Each point within a patch is then given **polar coordinates** relative to the patch centre: `rho`
(geodesic distance out) and `theta` (angle around). This is what lets a neural network treat a
curved surface patch like a flat image it can scan.

### Outputs
- `data_preparation/01-benchmark_surfaces/<ID>_<chain>.ply` — the surface with features.
- Precomputed patch arrays: `p1_list_indices.npy` (which vertices are in each patch),
  `p1_rho_wrt_center.npy`, `p1_theta_wrt_center.npy`, `p1_input_feat.npy`, `p1_mask.npy`.

### Cost — this is the pipeline's bottleneck
The README says **about 2 minutes per protein**, and names the slow parts: computing the angular
coordinates (multidimensional scaling), the Poisson–Boltzmann electrostatics, and mesh
regularisation. It also warns that storage balloons, because storing a patch for every vertex
duplicates data heavily — the paper's full dataset is **1.4 TB**, and MaSIF-search's own training
set needs **about 400 GB**.

### Specific risks for *our* targets
1. **Short peptides.** A 7–13 residue peptide has a tiny surface. A 12 Å patch radius may exceed
   the whole peptide, so every patch is nearly the same patch. The network was trained on protein
   surfaces where a patch is a genuine local region. **(verify by inspecting how many vertices a
   test peptide's surface has.)**
2. **Phosphorylated residues.** `SEP`, `TPO`, `PTR` are non-standard residues. `reduce`, PDB2PQR
   and the charge-assignment code all use lookup tables keyed on residue name. If those tables
   lack entries for SEP/TPO/PTR, the phosphate may be silently dropped or given zero charge —
   which would destroy exactly the signal we are trying to detect. **This must be checked
   explicitly, by confirming the phosphate atoms survive into the `.ply` and carry charge.**
   This is the highest-priority unknown in the project.

---

## Phase 3: fingerprints and ultrafast search (MaSIF-search)

### Purpose
Convert each patch into a short vector such that **patches that bind each other have vectors that
are close together**. Then searching for binding partners becomes searching for nearby vectors,
which is enormously fast.

### What the network is
A **geometric convolutional neural network**. Ordinary CNNs slide a filter over a grid of pixels.
You cannot do that on a curved surface — there is no grid and no consistent "up". MaSIF's solution
(following MoNet / geodesic CNNs) is to lay a **polar grid** over each patch — in the code,
`n_rhos = 5` rings by `n_thetas = 16` angular bins — and learn Gaussian filters positioned on that
grid. Each filter responds to a pattern of features at particular distances and angles from the
patch centre.

**The rotation problem and how it is solved.** A patch has no natural orientation; there is no
reason to call one direction `theta = 0`. So the network computes its response at
`n_rotations = 16` different rotations of the grid and takes the **maximum** (`tf.reduce_max`).
The result does not depend on how you happened to orient the patch. This is why the descriptor is
a property of the surface shape, not of an arbitrary coordinate choice.

**Descriptor size.** `n_thetas * n_rhos = 16 × 5 = 80`. So each patch becomes **80 numbers**,
after a final fully connected layer (`MaSIF_ppi_search.py` line ~295).

### How it was trained — the part that makes it work
The network was trained on **real protein–protein complexes from the PDB**. For each true
interface, the two patches that actually touch form a *positive pair*; random patch pairs are
*negatives*. The loss pushes positives' descriptors together and negatives' apart
(`compute_data_loss` in `MaSIF_ppi_search.py`). So the network was never told what chemistry
means; it learned from thousands of real examples what complementary surfaces look like.

### The inversion — and a correction to the project document
Complementary surfaces are not *similar*, they are *opposite*: bump meets dip, plus meets minus.
To make matching a nearest-neighbour search, MaSIF flips the target so its descriptor describes
**the ideal partner** rather than itself. Then "most complementary" becomes "closest vector".

**Important detail the docx gets slightly wrong.** The project document says to invert the
descriptors by multiplying by −1 except hydropathy. In the code
(`masif_modules/train_ppi_search.py`, `construct_batch_val_test`) the flip is applied to the
**input features before the network**, and it does two things:

```python
batch_input_feat = -batch_input_feat          # negate all five features
batch_theta_coords = 2*np.pi - batch_theta_coords   # mirror the angle (chirality!)
if batch_input_feat.shape[2] == 5 or == 3:
    batch_input_feat[:, :, -1] = -batch_input_feat[:, :, -1]   # undo for hydropathy
```

Two things to notice. First, hydropathy is negated and then negated back, i.e. **left alone**,
because water-hating attracts water-hating rather than its opposite. Second, the **angle is
mirrored**. That is a reflection, and it matters because two surfaces facing each other are mirror
images in their shared plane. Negating output descriptors by hand would miss this entirely.

**Practical consequence:** use the repo's own `compute_descriptors.sh`, which writes both
`p1_desc_straight.npy` and `p1_desc_flipped.npy`. Never negate descriptors manually. If a
professor asks about the inversion, this is the precise and correct answer, and spotting the
discrepancy with the docx is a point in your favour.

### The search itself
For a chosen patch on the target, compute the **Euclidean distance** between its flipped 80-vector
and the straight 80-vector of every patch of every candidate binder. Sort. Keep the best K
(the docx says 1,000–2,000). This is just `np.linalg.norm` over a matrix — it scales to millions
of patches.

### Why a second stage is unavoidable
A matching descriptor says *this patch looks like the right kind of surface*. It says nothing
about whether the two molecules can be physically placed together: the rest of the binder might
crash straight through the target. Descriptor matching is **local and orientation-free**, so it
cannot see global clashes. That is Phase 4's job.

### Pretrained weights
Already in the repo: `data/masif_ppi_search/nn_models/sc05/all_feat/model_data/`. Nobody needs to
spend the 40 hours of training or 400 GB the README describes for training from scratch.

---

## Phase 4: alignment and rescoring — your part

### Purpose
Take the shortlist of "patches that look right" and establish, in 3D, whether each candidate can
genuinely be placed against the target — then score how good that placement is.

### Step 4a — Choose where on the target to bind
You pick a **centre vertex** on the target surface: the patch you want a partner for.

This is where the original MaSIF benchmark code cannot be used directly, and it is worth
understanding why. `second_stage_alignment_nn.py` picks the centre using
`p1_sc_labels.npy` — shape-complementarity labels, computed by comparing the two chains of a
**known complex**. That is legitimate for benchmarking (the question there is "can we rediscover
the known answer?"), but it is circular for discovery: it uses the partner you are trying to find.

A lone predicted peptide has no partner, so those labels do not even exist (single-chain
preparation produces no `*_sc_labels.npy` at all). The adapted script therefore takes the centre
from you (`--center-vertices`) or samples several spread across the surface
(`--auto-centers`, farthest-point sampling).

**Give explicit centres when you know the biology** — for a phosphopeptide, the region around the
phosphate is the obvious choice. This is the most consequential human judgement in the stage, and
a good thing to say out loud in a presentation.

### Step 4b — Build the two patches
- Pull the patch vertices from `*_list_indices.npy`.
- Push points **0.25 Å outward** along their normals. (A normal is the arrow pointing straight out
  of the surface at that point.) This small expansion helps alignment, since real contacting
  surfaces interpenetrate slightly in a mesh representation.
- **Flip the target's normals.** Two surfaces that face each other have normals pointing in
  opposite directions. Flipping makes "facing" register as "aligned" to the geometry code.

### Step 4c — RANSAC: rough placement
RANSAC = **RA**ndom **SA**mple **C**onsensus. The problem: find the rigid motion (rotation +
translation — 6 numbers) that best puts the binder patch against the target patch, using
descriptor similarity as the hint about which points correspond.

The algorithm, repeated ~2,000 times:
1. Pick **3** points at random on the binder patch.
2. For each, find a target point with a similar descriptor.
3. Those 3 pairs determine a unique rigid motion. Compute it.
4. Apply it to the whole patch and count how many points land close to the target surface
   ("inliers", within `ransac_radius = 1.0` Å).
5. Keep the motion with the most inliers.

Three cheap sanity checks reject nonsense early:
- **Edge length** (`CorrespondenceCheckerBasedOnEdgeLength(0.9)`): the triangle formed by the 3
  binder points and the triangle formed by their 3 target partners must have side lengths agreeing
  within 10%. A rigid motion cannot stretch distances, so if they disagree the correspondence is
  wrong. This one check removes the overwhelming majority of bad samples.
- **Distance** (`CorrespondenceCheckerBasedOnDistance(1.5)`): matched points must end up within
  1.5 Å.
- **Normal** (`CorrespondenceCheckerBasedOnNormal(π/2)`): the surfaces must roughly face each
  other, not point the same way.

**Why random sampling rather than fitting all points?** Because most descriptor matches are wrong.
A least-squares fit to mostly-wrong correspondences gives a wrong answer. RANSAC only needs a few
*correct* matches to appear together in one random draw, which is why it tolerates a majority of
bad data. That robustness is the whole reason it is used.

### Step 4d — ICP: fine placement
**I**terative **C**losest **P**oint polishes the RANSAC result. Repeat until converged: for each
binder point find the nearest target point, compute the small motion that minimises those
distances, apply it. MaSIF uses the **point-to-plane** variant — it minimises distance to the
local target *surface* rather than to a specific point, which converges better and is more
accurate on smooth surfaces. Started at `1.0` Å maximum correspondence distance.

ICP only finds a local optimum, which is exactly why RANSAC has to go first: ICP polishes, RANSAC
finds the right basin.

### Step 4e — Score with the 1D CNN
Now a second, small network judges the placement. For each of up to **200** points of the placed
binder patch it takes three numbers:

| Feature | Meaning | Good value |
|---|---|---|
| `1 / distance to nearest target point` | how tightly the surfaces touch | large |
| `1 / descriptor distance to that point` | are the touching surfaces chemically compatible | large |
| `dot product of the two normals` | are they facing each other | near −1 |

The network is six `Conv1D(kernel_size=1)` layers with batch normalisation and ReLU (8, 16, 32,
64, 128, 256 filters), then **global average pooling**, then dense layers 128→64→32→16→8→4→2 with
a softmax. Output: the probability that this is a true binding placement.

Two architectural points worth knowing:
- `kernel_size=1` means each point is processed **independently** — the network learns "what does
  one good contact point look like", not a pattern across neighbouring points.
- **Global average pooling** then aggregates over all points, which makes the output independent
  of point ordering and of how many points there are. This is the same trick PointNet uses, and it
  is the right structure for an unordered set of contacts.

### Step 4f — Rank and export
Sort by score, keep the top 10–50, and write out the 4×4 transformation matrices plus the binder
PDBs moved into the target's coordinate frame — ready for Phase 5.

### What was built and what was verified
`bio/phase4/phase4_align_rescore.py`, with `PHASE4_README.md` listing every parameter kept and
every change made. Verified here:
- The pretrained scorer was re-implemented in numpy (so Phase 4 needs no TensorFlow) and
  **matches the original Keras network to 5.7 × 10⁻⁸** on the same weights.
- On a synthetic test with a known answer: the true complementary binder ranked **first** (score
  1.000), the hidden rigid motion was recovered to **0.67 Å**, and random decoys scored **at most
  0.021**.
- **Not verified:** anything on real MaSIF output, because Phases 2–3 have not produced any yet.

One honest caveat recorded in that README: modern Open3D changed the RANSAC API (it now takes a
`mutual_filter` flag and a *confidence*, where the original passed `max_validation=500`). The
script assumes confidence `0.999`. This is the one place where numbers could legitimately differ
from published MaSIF results.

### How to interpret the score — and how not to
The score is a **relative ranking of surface complementarity**, between 0 and 1. It is not a
binding affinity, not a free energy, and not a probability that the molecule works as a
diagnostic. Treating it as an affinity would be a serious overstatement, and is the kind of thing
an examiner will probe.

---

## Phase 5: docking and refinement — your part

### Purpose
Take the best few placements and compute, with real physics, how strongly they bind.

### Why Phase 4 is not enough
Phase 4 reasons entirely about **surfaces**. It knows nothing about flexibility (side chains
rotate; loops move), nothing about the energetic cost of displacing water from the interface, and
nothing about entropy — the fact that binding freezes motion, which costs free energy. Docking
addresses these with an explicit energy function.

### Why Phase 4 still matters upstream
Phase 4 narrows thousands of candidates to 10 to 50 and predicts where each one binds. Docking
every candidate from the Phase 3 shortlist would be far too slow, and CB-Dock2 is a web server
submitted one job at a time, so the shortlist has to be short before Phase 5 starts.

### The tool: CB-Dock2 (professor's choice, replaces LightDock)
CB-Dock2 (https://cadd.labshare.cn/cb-dock2/) is a free web server for **protein-ligand blind
docking**. Its pipeline: **CurPocket** finds concave regions on the receptor surface and ranks
them by size; the server docks into the **top 5 cavities** by default, centring a box on each
cavity and sizing it from the cavity and the ligand with a 10 Å margin; **AutoDock Vina** docks
the flexible ligand into each box with the receptor rigid; CB-Dock2 adds **FitDock**, which also
fits the ligand using a similar complex from the BioLiP database when one exists.

Inputs: receptor as **PDB**; ligand as **SDF, MOL2, MOL, PDB** or a **SMILES** string.
Outputs: a ranked table with Vina scores (kcal/mol), cavity size, box centre and size, contact
residues, a 3D viewer and downloadable poses.
Reported accuracy: CB-Dock placed the top pose within 2 Å for **69.4%** of the Astex benchmark
(plain blind docking: 38.8%); CB-Dock2 reports about **85%** within 2 Å. About a minute of
compute per job.

**This changes the shape of Phase 5.** The LightDock plan was "start from the Phase 4 pose and
refine it locally". CB-Dock2 cannot be restrained to a site, so Phase 5 becomes "dock
independently, then measure whether CB-Dock2 lands where Phase 4 said". Two unrelated methods
agreeing is useful evidence in its own right.

### Fit to our problem — say this honestly
1. **Which molecule is the receptor.** A 7 to 13 residue peptide has almost no pocket, so cavity
   detection on the peptide is close to meaningless. For protein binders the setup should be
   reversed: **receptor = the binder protein, ligand = the target peptide**. That matches the
   biology of 1YCR (p53 peptide in the MDM2 cleft) and 1YWT (phospho-peptide in the 14-3-3 groove).
2. **Small molecules and macrocycles.** Both partners are then small and neither is a good
   receptor. CB-Dock2 is a weak fit; a local Vina run with a box taken from the Phase 4 pose fits
   better.
3. **Protein-protein docking.** CB-Dock2 is a protein-ligand server. Some listings mention
   protein-protein docking for this group's tools **(check)**, but the published work is
   protein-ligand.
4. **Peptides as Vina ligands.** Vina searches one dimension per rotatable bond, and AutoDock
   preparation caps active torsions (32 in standard AutoDock) **(check for CB-Dock2)**. The 1YWT
   phospho-peptide is short enough; the ~13-residue p53 peptide is near the limit. Mitigations:
   trim the peptide to its contact residues, or fix the backbone.
5. **The phosphate.** Vina has **no explicit electrostatics term** — charged contacts enter mainly
   through its hydrogen-bond term — so it may under-reward exactly the phospho-specific pose we
   care about. The phosphate must also survive conversion to SDF/MOL2 with a sensible protonation
   state (usually -2 at pH 7.4).

### Steps
1. **Prepare.** Remove water and unwanted heteroatoms (the team's `*_clean.pdb` files), add
   hydrogens at pH 7.4, keep the phosphate. Convert the ligand with Open Babel
   (`obabel peptide.pdb -O peptide.sdf -h`), then confirm the phosphate atoms survived. Use RDKit
   for small-molecule 3D geometry.
2. **Record the Phase 4 site.** From each Phase 4 pose, list the residues within ~5 Å across the
   interface. This is the prediction CB-Dock2 will be tested against.
3. **Dock.** Submit receptor plus ligand to CB-Dock2 with default settings (top 5 cavities).
   Download the score table and poses.
4. **Compare with Phase 4.** Which cavity was chosen; do its contact residues overlap the Phase 4
   contacts; what is the RMSD between the CB-Dock2 pose and the Phase 4 pose.
5. **Rank.** By Vina score, with agreement with Phase 4 recorded alongside.
6. **Validate** three ways:
   - *Agreement:* CB-Dock2 pose versus Phase 4 pose. Two independent methods converging is
     evidence; large disagreement is informative too.
   - *Benchmark:* run 1YCR and 1YWT the same way and compare with the crystal complex, using
     **interface RMSD**, not only peptide Cα RMSD.
   - *Negative controls:* include binders that should not work and check they score worse. Without
     this you have no evidence of specificity, only of enthusiasm.

### Limits to state in any write-up
The Vina score is a relative ranking, not a measured affinity. The receptor is rigid, so induced
fit is not modelled. Accuracy falls when the cavity is much larger than the ligand and on apo
structures. And there is no electrostatics term, which matters for a phosphate-driven interaction.

### The earlier LightDock work
`docking/` holds the team's LightDock runs for 1YCR and 1YWT. Keep them as prior work and label
them as LightDock; re-running those two complexes through CB-Dock2 is the natural way to show the
new route works.
### A problem to fix before presenting
`Benchmark_Report_Docked_Peptides_vs_RCSB_Native.md` reports 2.673 Å (1YCR) and 2.305 Å (1YWT)
backbone RMSD — both under the conventional 3 Å "correct binding mode" threshold, which is good.
**But all ten poses gave identical RMSD**, and the report itself flags that the ten files may hold
identical coordinates. Check whether `fixed_top_1..10.pdb` actually differ (compare coordinates or
file hashes). If they are identical, the pose *ranking* means nothing and only the single pose is
evidence. Better to find this yourself than to have an examiner find it.

---

# Part III — The MaSIF repository: what is in it, what you used, and why

## 3.1 What MaSIF is
MaSIF (Molecular Surface Interaction Fingerprints) accompanies Gainza, Sverrisson et al.,
*Nature Methods* 17, 184–192 (2020), "Deciphering interaction fingerprints from protein molecular
surfaces using geometric deep learning". The README describes it as a **proof-of-concept** and "a
tutorial, and the basis for researchers to exploit MaSIF in protein-surface learning tasks" — so
it is deliberately a toolkit to adapt, not a finished product. That framing is useful: adapting it
is the expected use, not a workaround.

## 3.2 What is inside

| Location | Contents | Used? |
|---|---|---|
| `source/data_preparation/` | protonate, triangulate, compute features, cut patches (`01-pdb_extract_and_triangulate.py`, `04-masif_precompute.py`) | **Yes — all of Phase 2** |
| `source/triangulation/` | MSMS wrapper, mesh fixing, hydrophobicity, charges, APBS | Yes, indirectly |
| `source/geometry/` | polar coordinates on the surface; Open3D version shim | Yes, indirectly |
| `source/masif_modules/` | the geometric CNN (`MaSIF_ppi_search.py`) and training code | **Yes — Phase 3 descriptors** |
| `source/masif_ppi_search/` | descriptor computation, RANSAC/ICP alignment, scoring network | **Yes — basis of Phase 4** |
| `data/masif_ppi_search/nn_models/sc05/all_feat/model_data/` | pretrained MaSIF-search weights | **Yes** |
| `.../transformation_training_data/models/nn_score/` | pretrained Phase 4 scoring network | **Yes** |
| `source/masif_site/` | predicts *where* on a protein interactions happen | No — but see below |
| `source/masif_ligand/` | classifies which small-molecule cofactor binds a pocket | No |
| `comparison/` | benchmark comparisons against other methods | Useful reference |
| `source/masif_pymol_plugin/` | visualise surfaces in PyMOL | Useful for figures |

**MaSIF-site is worth a second look.** It predicts which surface patches are likely to be
interaction sites. That is precisely the "which centre vertex should I use?" question Phase 4 has
to answer by hand. Running MaSIF-site on the target peptide to choose patch centres would be a
principled improvement, and it is already in the repo. **(verify it behaves sensibly on a very
small peptide surface.)** Suggesting this unprompted would read well in a presentation.

## 3.3 Why MaSIF is the right tool here
1. **It matches the problem.** We need to search a library for a complementary *surface*. MaSIF is
   built to make surface complementarity searchable as vector distance. Other methods answer
   neighbouring but different questions.
2. **It is fast at the right stage.** Fingerprints reduce library screening to nearest-neighbour
   search, which is the only way to look at a large library.
3. **It is pretrained and published.** Peer-reviewed, with weights included. You inherit both
   credibility and about 40 hours of GPU training.
4. **It handles chemistry, not just shape.** The electrostatics and hydrogen-bonding features
   matter enormously for a **charged** phosphate group, which is the specificity signal we care
   about. A pure shape-matching method would be much weaker here.
5. **It is explicitly designed to be adapted.** Per its own README.

---

# Part IV — Alternatives: is there really nothing else?

A fair question, and the honest answer is that there are several alternatives, each solving a
different part of the problem. The table below is from general knowledge rather than from the
folder, so **verify current versions, licences and availability** before citing any of it.

| Approach | What it does | Why not used as the core here |
|---|---|---|
| **AlphaFold-Multimer / AlphaFold 3 / Boltz-type co-folding** | Predict the structure of a complex directly from the sequences of both partners | Predicts *a* complex given a pair; it does not **search a library**. Running it over thousands of candidates is far too slow for screening. **Excellent as a Phase 5 cross-check** on the final few — arguably the single best addition to this pipeline. Also known to be weaker on peptide complexes and on modified residues. |
| **RFdiffusion + ProteinMPNN** | *Generate* a new binder designed against your target, rather than searching for one | A genuinely strong alternative — and the AIPDx guide in the bio folder lists it as a later-stage component, so the professor is aware of it. It is **generative, not retrieval**: you get novel proteins that must then be expressed and tested, whereas a library search can return scaffolds that already exist and are known to be manufacturable. Also needs more compute and expertise. Complementary, not a replacement. |
| **dMaSIF** | A later, differentiable, much faster MaSIF that computes surfaces and features on the fly on GPU | **The most relevant alternative**, and it fixes MaSIF's two worst problems (slow preprocessing, enormous storage). Not in the repo, and the professor specified this repo. Worth naming in a presentation as the obvious scaling path. |
| **Rosetta / FlexPepDock** | Physics-based docking and design, including peptide-specific protocols | Very accurate but far too slow for screening thousands, and licensing is restrictive. Belongs in Phase 5 refinement, not in search. |
| **Classical docking across a library (Vina, HADDOCK, LightDock)** | Dock every candidate | Minutes to hours each. Fine for 50 candidates, impossible for 100,000. This is exactly the problem Phase 3 exists to solve. |
| **Pharmacophore / shape-based screening (ROCS and similar)** | Match 3D shape and chemical features of small molecules | Mature and fast, but designed for small molecules against a pocket, not for protein-surface complementarity. Relevant if the binder library turns out to be small molecules. |
| **Sequence-embedding search (ESM-2, ProtT5 + FAISS)** | Find similar *sequences* in a large database quickly | Finds sequence similarity, which is not the same as structural complementarity. Two binders with unrelated sequences can bind the same surface. Listed in the AIPDx guide for other purposes. |
| **Experimental display methods (phage, mRNA, yeast display)** | Select real binders from huge libraries in the lab | **The gold standard, and genuinely better at finding binders than any computational method.** It is also slower, costlier, and needs the target peptidoform in purified form. The computational pipeline exists to reduce how much of this you must do — not to replace it. Saying this plainly is a strength, not a weakness. |

**The honest summary for a presentation:** MaSIF was chosen because the task is *library search by
surface complementarity*, which is the one thing MaSIF is specifically built for, and because the
professor specified it. The strongest realistic improvements are dMaSIF for speed, MaSIF-site for
choosing the patch centre, and AlphaFold-Multimer as an independent check on the final candidates.

---

# Part V — Scaling up: what goes wrong on a big library

Everything above works on a handful of molecules. A real screen might involve 10,000 or 100,000
binder scaffolds. Here is what breaks, roughly in the order you will hit it.

## 5.1 Preprocessing time
At the README's ~2 minutes per molecule, 10,000 binders is about **14 days of single-core compute**.

*Mitigations:* it parallelises perfectly — one molecule per core, no communication. The repo ships
SLURM scripts (`data_prepare.slurm`) for exactly this. On 100 cores it is a few hours. Failing
that, dMaSIF computes features on GPU on the fly and avoids the step. **Prepare the library once
and reuse it** — it never changes between target peptides, which is the key insight: the expensive
part is a one-time investment amortised over every future target.

## 5.2 Storage
The paper's dataset is 1.4 TB; MaSIF-search training needs ~400 GB. The cause, which the README
states plainly, is patch duplication: a patch is stored for every vertex, so each surface point
appears in many patches. 10,000 binders could plausibly reach **tens of terabytes**.

*Mitigations:* keep only the 80-number descriptors for screening (tiny — 10,000 molecules at
~3,000 patches each is about 2.4 GB in float32) and keep the heavy patch files **only for the
shortlisted few**, regenerating on demand. The README itself says the duplication is a known
inefficiency they hoped to remove.

## 5.3 Search time
Comparing one target descriptor to 30 million binder descriptors is a single matrix operation —
seconds. This stage genuinely scales.

*If it ever does not:* approximate nearest-neighbour indexing (FAISS, which the AIPDx guide already
mentions) gives sub-linear search. Unlikely to be needed.

## 5.4 Phase 4 cost
RANSAC at ~2,000 iterations per candidate is the expensive stage. With K = 2,000 candidates and a
few target centres you have thousands of alignments. Measured on the synthetic test here,
40 alignments took **1.6 seconds**, so 2,000 would be roughly a minute or two — but synthetic
patches are small and clean, and real patches have more points, so **treat that as a lower bound**.

*Mitigations:* parallelise over candidates (they are independent); reduce RANSAC iterations with a
quality check; prefilter by descriptor distance more aggressively.

## 5.5 False positives — the real scientific problem
This is the one that matters most, and the one an examiner will press on.

Searching a large library guarantees that some candidates match **by chance**. With 30 million
patches, even a one-in-a-million coincidence appears 30 times. Worse, the scoring CNN was trained
to separate true interfaces from *random* pairs — it has never been asked to separate true
interfaces from *the best of millions of chance matches*, which is a much harder discrimination.
The published benchmark asks "does the known partner rank highly?", not "are the top hits real?",
so a good benchmark result does not directly tell you the false-positive rate.

*Mitigations, in order of value:*
1. **Negative controls.** Include binders known not to bind, and unrelated decoy targets. If decoys
   score like real hits, the pipeline is not discriminating. Without this you have no specificity
   evidence at all.
2. **Orthogonal validation.** Require agreement between Phase 4 and Phase 5, and ideally an
   independent method (AlphaFold-Multimer) on the finalists. Independent methods failing in the
   same way is much less likely.
3. **Rank stability.** Rerun with different random seeds and different target centres. Candidates
   that survive are more trustworthy.
4. **Keep the funnel steep and accept that the output is a hypothesis list.** The pipeline's
   deliverable is "test these five first", not "these five work".

## 5.6 Specificity against the rest of the blood proteome
A capture ligand must bind your peptidoform **and not** the thousands of other things in blood —
including, critically, the *unmodified* version of the same peptide. The pipeline as described
optimises affinity for one target and never checks the rest.

*Mitigation:* screen the finalists **against off-targets** — above all the unphosphorylated
peptide, and the other peptidoforms. A candidate that binds both forms equally is useless as a
diagnostic no matter how high its score. The AIPDx guide calls this "screen against off-targets",
so it is part of the intended design; make sure it actually happens.

## 5.7 Short and modified peptides
Already flagged in Phase 2, repeated here because it is a scaling issue too: if the surface and
charge tools mishandle `SEP`/`TPO`/`PTR`, every single result in a large screen inherits the same
systematic error. **Validate this on one peptide before running anything large.**

## 5.8 Compounding errors
Phase 1 predicts a structure (uncertain), Phase 2 builds a surface from it (inherits the
uncertainty), Phase 3 compares descriptors (inherits again), and so on. A 2 Å error in the Phase 1
peptide conformation can change which patches exist at all. The benchmark against 1YCR and 1YWT
exists precisely to bound this, which is why it is more important than it looks: it is the only
measurement of how much the error chain costs.

---

# Part VI — Questions you are likely to be asked

**Why not just use an antibody?**
Antibodies struggle to distinguish peptidoforms that differ by a single phosphate, and raising one
takes months with no guarantee. The point of a designed capture ligand is specificity for the
modification state.

**Why predict the structure instead of using an experimental one?**
Most target peptidoforms have never been crystallised. Where an experimental structure exists we
use it — that is what the 1YCR and 1YWT benchmarks do.

**Short peptides are disordered. Doesn't that invalidate Phase 1?**
It is the pipeline's biggest weakness and we should say so. The peptide may only adopt a defined
conformation on binding. Mitigations are recording pLDDT, using ensembles rather than one
conformation, and benchmarking against known complexes.

**Why does the network's descriptor not depend on patch orientation?**
It computes its response at 16 rotations of the polar grid and takes the maximum, so the result is
rotation-invariant by construction.

**Why invert the target descriptor?**
Because complementary surfaces are opposite, not similar; inverting turns "most complementary" into
"nearest vector", which makes the search a nearest-neighbour problem. In the code the flip is
applied to the input features and also mirrors the angular coordinate — it is not simply negating
the output descriptor, which is what the project document says.

**Why both RANSAC and ICP?**
RANSAC finds roughly the right placement while tolerating mostly-wrong correspondences. ICP
polishes but only converges locally. RANSAC finds the basin; ICP finds the bottom of it.

**What does the Phase 4 score mean?**
A relative ranking of surface complementarity, 0 to 1. Not a binding energy and not an affinity.

**How do you know the pipeline works?**
We benchmark on complexes with known structures (1YCR: p53 peptide with MDM2; 1YWT: phosphorylated
Raf-1 peptide with 14-3-3) and check whether the real partner is recovered and the pose matches the
crystal structure. Phase 4 has so far only been validated on synthetic data with a known answer;
the 1YCR positive control is the next step.

**What stops you returning things that match by accident?**
Nothing, by itself — which is why negative controls, agreement between Phase 4 and Phase 5, and an
independent check on the finalists are necessary rather than optional. The output is a prioritised
hypothesis list for the lab.

**Why MaSIF rather than RFdiffusion, AlphaFold-Multimer or dMaSIF?**
Because the task is library search by surface complementarity, which is what MaSIF is built for.
AlphaFold-Multimer predicts one complex at a time and is too slow to screen with, though it is the
best independent check on the finalists. RFdiffusion generates new binders rather than finding
existing ones — complementary, and listed in the AIPDx plan as a later component. dMaSIF is the
natural upgrade for speed and storage and is the obvious next step at scale.

**What would you do differently with more time?**
Use MaSIF-site to choose patch centres instead of choosing by hand; move to dMaSIF for scale; run
peptide ensembles rather than single conformations; and add explicit off-target screening against
the unmodified peptidoform, since that is what decides whether a diagnostic actually works.

---

# Appendix: cross-reference of files

| File | Role |
|---|---|
| `AI-Driven Capture Ligand Discovery Pipeline (1).docx` | the project specification, five phases |
| `AIPDx_Step_1_Guide (1).docx` | background and vocabulary for Phase 1 benchmarking |
| `import os.py` | Phase 1 implementation |
| `Benchmark_Report_Docked_Peptides_vs_RCSB_Native.md` | docking benchmark vs crystal structures (see the identical-RMSD caveat) |
| `docking/` | earlier LightDock runs and RMSD tables (prior work; Phase 5 now uses CB-Dock2) |
| `masif-master/` | the MaSIF repository |
| `phase4/phase4_align_rescore.py` | Phase 4 implementation |
| `phase4/PHASE4_README.md` | what was kept, changed, tested and not tested in Phase 4 |
| `Phase5_docking_plan.md` | Phase 5 plan |
| `Phase1-3_recap_and_handover.md` | the file-format contract with the Phase 2/3 owner |
| `Study_Guide_Phases_1-5.md` | the shorter version of this document |
