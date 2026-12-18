# The pipeline explained from scratch

Written 2026-11-28. This is the "explain it to me like I know nothing" version. `GUIDE.md` is the
quick reference for someone who already understands the project; this file is the one that teaches
you the project. Nothing is assumed — not biology, not chemistry, not machine learning.

Read it top to bottom once. It builds up, so skipping ahead will not work.

---

# Part 0: The words, in plain English

Every one of these shows up in the code. None of them is complicated once someone says it plainly.

**Protein.** A long chain of small parts joined end to end, which folds up into a specific 3D shape.
Think of a long piece of wire that always crumples into exactly the same shape every time you drop it.

**Amino acid, or residue.** One link in that chain. There are 20 kinds. "Residue 23" means the
23rd link. The code says `residue` constantly; it just means "one link, at one position".

**Peptide.** A *short* protein. That is the only difference. Ours is about 13 links long.

**Sequence.** The order of the links, written as letters, one letter per amino acid — `ETFSDLWKLL`.
This is all you need to know to predict the shape, which is what Phase 1 does.

**Modification, or PTM.** A small chemical decoration stuck onto one link after the chain is built.
The one we care about is a **phosphate** — a cluster of one phosphorus and some oxygen atoms,
carrying a strong negative electrical charge. A link with a phosphate on it is written `SEP`
instead of `SER`. This matters enormously: the whole point of the project is building something
that can tell "this peptide" apart from "this peptide *with a phosphate on it*".

**PDB file.** A plain text file listing every atom and where it is in space. One line per atom:
what element it is, which residue it belongs to, and three numbers for its x, y, z position.
You can open one in Notepad. That is genuinely all it is.

**Target.** The thing we want to catch — our peptide.

**Binder, or scaffold, or ligand.** A candidate molecule that might grab the target. We have a
library of nine of them.

**Surface.** Imagine shrink-wrapping the protein. The wrapping film is the surface. Proteins do not
touch each other with their insides — they touch with their *outsides* — so the surface is where
all the interesting action is. This is the single idea the entire project is built on.

**Mesh, vertex, face.** A computer cannot store a smooth curved surface, so it approximates it with
thousands of tiny triangles, like a low-poly video game model. A **vertex** is a corner point of a
triangle. A **face** is one triangle, stored as "corners number 412, 413 and 587". Our peptide's
surface has 592 vertices; the bigger binder proteins have up to 19,327.

**Normal.** At each vertex, an arrow pointing straight out of the surface, away from the protein.
It tells you which way is "out". You will see these used to decide whether two surfaces are facing
each other or facing the same way.

**Features.** At every single vertex we calculate five numbers describing what that spot is like:

- **Shape index** — is this spot a bump, a dent, a ridge or a valley?
- **Distance-dependent curvature** — how sharply does it curve, measured over a wider area?
- **Hydropathy** — does this spot hate water (oily) or like water?
- **Electrostatics** — is this spot positively or negatively charged?
- **Hydrogen bond donor/proton acceptor** — can this spot make a particular kind of sticky chemical
  bond, and in which direction?

Two of those are about *shape*, three are about *chemistry*. Together they describe a spot the way
you would describe a place on a jigsaw piece: "sticking out, a bit oily, slightly positive".

**Patch.** A small circular region of the surface — one vertex plus all its neighbours within a
certain distance, measured by walking *across the surface*, not through the air. Think of putting a
coin down on the surface and taking everything underneath it. Every vertex gets its own patch, so a
surface with 592 vertices has 592 overlapping patches. Patches are the unit the whole method works
in, because a binding site is a *region*, not a single point.

**Geodesic distance.** Distance measured by walking along the surface rather than flying straight
through. Two points on opposite sides of a thin wall are close in a straight line but very far
apart if you have to walk around. Patches use geodesic distance because molecules touch along the
surface.

**Descriptor, or fingerprint.** The clever part. Take a patch — hundreds of vertices, five numbers
each — and squash it all down into just **80 numbers** that capture what that patch is *like*.
The squashing is done by a trained neural network. The useful property: two patches that look and
behave similarly get similar sets of 80 numbers, and two that do not, do not. So instead of
comparing complicated 3D shapes, you compare 80 numbers, which a computer can do millions of times
a second.

**Latent space.** Just a fancy name for "the world of those 80 numbers". "Close in latent space"
means "the 80 numbers are similar", which means "those patches are alike".

**Euclidean distance.** Ordinary straight-line distance. For 80 numbers: subtract them pairwise,
square each difference, add them up, take the square root. Small answer = very similar.

**Complementary.** Not *the same as* — the **opposite of**, in the way a key is the opposite of a
lock. A bump fits a dent. A positive charge fits a negative charge. This is why the code flips the
target's features: we are not looking for something that looks *like* our peptide, we are looking
for something shaped like the *hole* our peptide would fit into.

**Alignment.** Sliding and rotating one object until it sits correctly against another. The object
is never bent or resized, only moved and turned — that is called a **rigid** transformation.

**Transformation matrix.** A 4×4 grid of numbers that encodes one specific "rotate like this, then
slide like that". Apply it to every atom and the whole molecule moves as one piece.

**RANSAC.** A way of finding a good alignment by guessing. Pick three points at random on each
surface, assume they are supposed to match up, work out the movement that would make them match,
then check how many *other* points happen to line up as a result. Repeat 2,000 times and keep the
best. It sounds crude. It works extremely well, because a wrong guess almost never produces lots of
accidental agreement.

**ICP (Iterative Closest Point).** The polishing step after RANSAC. Nudge, check if the fit
improved, nudge again, repeat until it stops improving. RANSAC gets you roughly right; ICP gets you
exactly right.

**RMSD.** "Root mean square deviation" — one number for how far apart two structures are, in
Ångströms. **0 Å means identical.** Under 2 Å is usually "basically correct". Our control run gives
14 Å, which means "nowhere near".

**Ångström (Å).** A unit of length. One ten-billionth of a metre. An atom is about 1–2 Å across, so
these are atom-sized distances.

**Neural network.** A machine that takes numbers in and gives numbers out, where the conversion is
controlled by millions of internal dials. Someone tuned those dials by showing it thousands of
known-correct examples. We never tune anything — we use networks that the MaSIF authors already
trained, and only run numbers through them. "Pretrained weights" means "somebody else's finished
set of dials", and that is the `score_nn_weights.npz` file.

**Docker.** A way of shipping a program together with its entire operating system and every library
it needs, in one sealed box, so it runs identically anywhere. MaSIF needs a pile of awkward old
scientific software, so its authors packaged the lot. **That box is not installed on this machine**,
which is why Phases 1–3 cannot be re-run here.

---

# Part 1: What we are actually trying to do

Someone has a disease. A protein fragment in their blood would reveal it — but only if that
fragment carries a phosphate in a particular place. The same fragment *without* the phosphate means
nothing. The two are almost identical.

To build a blood test, we need a molecule that sticks to the phosphate version and ignores the
other. Stick that molecule to a plastic plate, pour blood over it, and it catches only what we want.
That molecule is the **capture ligand**, and finding it is the point of the whole pipeline.

Finding one in a lab means making and testing thousands of candidates, at weeks and real money
each. So we narrow thousands down to about five on a computer first, and the lab makes those five.

**The lock-and-key story**, which maps onto the five phases exactly:

1. **Phase 1** — build the lock. Predict our peptide's 3D shape from its sequence.
2. **Phase 2** — map the lock. Work out its surface and what every spot on it is like.
3. **Phase 3** — search the key catalogue. Turn surface patches into fingerprints, flip ours to
   describe the *ideal key*, and find catalogue keys with matching fingerprints.
4. **Phase 4** — physically try each key in the lock. Actually fit it in 3D and score the fit.
5. **Phase 5** — fine-tune the best keys and measure how tightly they hold. **Not built yet.**

---

# Part 2: `Pipeline.py` — Phases 1 to 3

One file, about 3,300 lines, holding all three phases. It is the file that produced everything in
`phase2_3_export/`. Below, I walk it in the order it runs. Line numbers are real — open the file
alongside this.

## 2.1 The setup at the top (lines 1–42)

```python
from dotenv import load_dotenv
load_dotenv()
```

Reads a hidden file called `.env` and loads what is in it as settings. This is how the secret API
key for the structure-prediction service gets in without being typed into the code where anyone
reading the file could steal it.

```python
MASIF_DOCKER_IMAGE = "pablogainza/masif:latest"
MASIF_WORKING_DIR  = "/masif/data/masif_ppi_search"
MASIF_SOURCE_DIR   = "/masif/source"
```

The name of the sealed box, and two paths *inside* it. Those paths do not exist on your computer —
they only exist inside the container. Worth noticing early, because it explains why there is no
copy of MaSIF in this folder.

## 2.2 Checking Docker is there — `check_docker()`, line 44

Runs `docker info` and looks at whether it succeeded. If Docker is missing it stops immediately with
a clear message rather than failing confusingly ten minutes later. Then it checks whether the MaSIF
box is already downloaded, and downloads it if not. **On this machine this is the function that
stops everything**, because Docker is not installed.

## 2.3 Phase 1, part one: finding out what to fold

`get_entities()` (line 103), `assign_roles()` (line 180), `select_representative_pair()` (line 226),
`get_sequence_and_ptm()` (line 268), all pulled together by `analyze_pdb()` (line 459).

We are testing the pipeline on a known answer: structure **1YCR**, a real experimentally-measured
structure of a p53 peptide sitting inside a pocket in a protein called MDM2. Because the true answer
is known, we can check whether the pipeline finds it.

These functions download the entry from the public structure database over the internet, and sort
out what is in it. A structure file contains several molecules and nothing labels which is which, so:

- `has_peptide_tag()` (line 168) looks at the text description for giveaway words.
- `assign_roles()` compares lengths — the short chain is the peptide (target), the long one is the
  binder.
- `get_sequence_and_ptm()` reads out the letter sequence *and* spots any modified residues, so a
  phosphate is not silently dropped.

Output: a sequence, and a list of which positions carry modifications.

## 2.4 Phase 1, part two: predicting the shape — `run_esmfold2()`, line 339

```python
api_key = os.environ.get("ESM_API_KEY")
client  = SequenceStructureForgeInferenceClient(...)
config  = FoldingConfig(...)
```

Sends the sequence to **ESMFold**, an AI model that predicts a protein's 3D shape from its sequence
alone. Biology's long-standing hard problem, now largely solved by machine learning. We do not run
it ourselves — we send the sequence over the internet and get coordinates back. The `Modification`
import is what lets us say "and there is a phosphate on residue 20", so the predicted shape accounts
for it.

What comes back is a **PDB file**: our peptide, as 3D coordinates. **That is Phase 1 finished.**
You can see the result at `phase2_3_export/phase1_predicted/1YCR_peptide_predicted.pdb`.

One honest caveat: a short peptide in real life is floppy and constantly changing shape. The
prediction gives one plausible snapshot, not "the" shape. Everything downstream inherits that
assumption.

## 2.5 Phase 1, part three: the candidate library — line 677 onward

```python
LIBRARY_PROTEINS = [("MDM4", "O15151"), ("p300", "Q09472"), ... ]
CONTROL_PROTEINS = [("MDM2", "Q00987")]
```

Ten candidate proteins, each named by its database code, plus MDM2 separately. MDM2 is the
**positive control** — the one we *know* binds our peptide. If the pipeline works, MDM2 should come
out near the top. If it does not, something is wrong. Deliberately including a known answer is the
most important habit in this whole project.

`download_alphafold_structure()` (line 2273) and `download_alphafold_library()` (line 2362) fetch
the predicted 3D shape of each from the AlphaFold database, trying several file versions
(`ALPHAFOLD_FILE_VERSIONS = (6, 5, 4)`) because not every protein has the newest.

**This is where the project's biggest weakness is born**, and it is worth understanding now rather
than being surprised later. These are *full-length* models of whole human proteins. Real proteins
have floppy, shapeless tails hanging off them, and AlphaFold models those tails in some arbitrary
position. For MDM2, the model's tail happens to lie right across the pocket our peptide is supposed
to sit in. We are handing Phase 4 a lock with a sock stuffed in it. See Part 5.

## 2.6 Phase 2, part one: adding hydrogen — `masif_protonate()`, line 1202

Experimental structures leave out hydrogen atoms — they are too small to see with the usual methods.
But hydrogen controls the chemistry we care about, so it has to be put back by calculation. A tool
called `reduce` does this.

`reduce` knows the 20 standard amino acids. It does not know `SEP`, our phosphate-bearing one. So
`build_reduce_het_dict()` (line 697) hand-writes a dictionary entry describing SEP, and
`add_missing_amide_hydrogens()` (line 921) fills in any backbone hydrogens still missing, placing
them by geometry — `place_amide_hydrogen()` (line 910) works out where a hydrogen must sit given the
positions of its three neighbouring atoms.

This is the shape of nearly all of Phases 2–3: **standard tools, hand-patched so the phosphate
survives.** Every one of those patches exists because the phosphate is the entire point, and the
off-the-shelf tools would quietly discard it.

## 2.7 Phase 2, part two: building the surface — `masif_build_surface()`, line 1845

Calls `run_masif_docker()` to run, inside the box:

1. **MSMS**, which rolls an imaginary water-sized ball over the molecule and records where it
   touches. That traced-out skin is the surface. (Why a ball: the surface that matters is the one
   another molecule can actually reach, not the one a mathematically infinitesimal point could.)
2. **PyMesh regularisation** (`fix_mesh`), which tidies the triangles so they are all roughly the
   same size — stretched and tiny triangles mixed together would bias everything measured on them.

Output: a `.ply` file, the mesh. `phase2_3_export/data_preparation/01-benchmark_surfaces/1YCR_A.ply`,
592 vertices.

## 2.8 Phase 2, part three: the five features — `masif_compute_features()`, line 1946

Computes, for every vertex, the five numbers from Part 0. The one with real machinery behind it is
the electrical charge, in `compute_apbs_with_ptm()` (line 1586), which runs a program called **APBS**
that solves the physics of how charge spreads through a molecule and the water around it.

APBS needs to be told every atom's charge and size. The program that normally supplies that,
`pdb2pqr`, does not know about `SEP`. So:

- `make_standin_pdb()` (line 1385) temporarily swaps the phosphate residue for an ordinary one that
  `pdb2pqr` *does* understand, so it does not choke;
- `patch_pqr_for_ptm()` (line 1458) then edits the result, putting the phosphate atoms back with
  correct charges and radii, and — the careful bit — adjusts the oxygen charges so the total comes
  out to exactly the intended value:

```python
oxygen_charge = round((total_charge - net) / len(oxygens), 4)
```

Work out how much charge is missing, split it evenly across the phosphate oxygens. Without this the
phosphate would be electrically invisible, and the pipeline would be blind to the one thing it exists
to detect.

`stage_features()` (line 1708) then writes a small report of what was found, including a direct
check: is the average charge near the phosphate actually more negative than elsewhere?

```python
report["charge_near_ptm"]  = float(vertex_charges[near].mean())
report["charge_elsewhere"] = float(vertex_charges[~near].mean())
```

A cheap, honest test that the hard part worked.

## 2.9 Phase 2, part four: cutting patches — `masif_extract_patches()`, line 2043

Runs MaSIF's `04-masif_precompute.py masif_ppi_search`, which cuts the **12 Å** patch around every
vertex and records which vertices belong to it. Output goes in `04b-precomputation_12A/`.

**Remember this number — 12 Å — and that only this one was run.** It causes real trouble in Phase 4.

**Phase 2 is now finished.** We have a surface, covered in triangles, every corner labelled with five
numbers, carved into overlapping patches.

## 2.10 Phase 3, part one: fingerprints — `masif_compute_descriptors()`, line 2118

Runs MaSIF's pretrained neural network over every patch, turning each one into **80 numbers**. Done
for the target and for all nine binders. Results land in `descriptors/`.

We did not train this network. The MaSIF authors trained it on thousands of known protein pairs,
and we are using their finished dials.

## 2.11 Phase 3, part two: the flip — `masif_invert_target()`, line 2190

The conceptual heart of the method, and the part most often misunderstood.

We do **not** want a binder whose surface resembles our peptide's. We want one that is its
**opposite**: bumps where we have dents, positive where we are negative. So we describe the ideal
partner by inverting the target's description — multiply by −1 — leaving hydropathy alone, because
oily sticks to oily rather than to its opposite.

The subtlety: MaSIF does not invert the 80 output numbers. It flips the *input* features before the
network and mirrors the patch's geometry, then runs the network, producing a file called
`p1_desc_flipped.npy`. That is the correct inverted fingerprint. The code uses that file as-is.

> **Do not negate `p1_desc_flipped.npy`.** It is already flipped. Negating it again would undo the
> whole idea, and it would fail silently — you would get results, just meaningless ones.

## 2.12 Phase 3, part three: the search — `masif_search()`, line 2555

```python
def masif_search(..., top_n = 1000, ..., top_pairs = 1500):
```

For every patch on every binder, measure the straight-line distance between its 80 numbers and our
inverted 80 numbers. Small distance = good candidate. Sort, keep the best.

This is why fingerprints are worth the trouble: comparing 80 numbers is almost free, so millions of
candidates can be screened in the time it takes to properly examine one.

Outputs `shortlist.csv` (binders ranked) and `shortlist_patches.csv` (1,500 patch pairs).

**An honest note on scale.** The specification describes searching a *massive* database of
macrocycles and engineered scaffolds. We search **nine proteins**. The machinery is built for the
big version; the input is tiny. Treat every ranking as a demonstration, not a result.

`report_known_binder()` (line 2861) then reports where MDM2 landed. It came **5th of 9** on
fingerprints alone — present, but not obviously winning.

## 2.13 Packing up — `export_for_phase4()`, line 3000

Copies everything Phase 4 needs into one folder and writes a `README.md` describing it. Deliberately
**leaves out the biggest files**, including `p1_list_indices.npy` — the record of which vertices
belong to which patch.

That omission is the direct cause of the next file's existence.

---

# Part 3: `phase4/` — fitting the candidates in 3D

Phase 3 compared fingerprints and never once checked whether a candidate physically *fits*. Phase 4
does that: take each shortlisted patch, actually move it in 3D until it sits against the target, and
score how good the contact is.

This code was adapted from MaSIF's own `second_stage_alignment_nn.py`. It runs in ordinary Python —
no Docker needed.

## 3.1 `masif_surface.py` — rebuilding what the export left out

Phase 4 needs the patch membership lists the export omitted. They cannot be regenerated by MaSIF
here (no Docker). But they are **a pure function of the mesh**, and the mesh *is* in the export. So
this file recomputes them using MaSIF's own method.

**`read_masif_ply()` (line 64)** — a hand-written reader for the `.ply` mesh files. Why not an
off-the-shelf one? Because MaSIF's files carry extra per-vertex columns between the coordinates and
the normals, which standard readers mangle, and because **the vertex order must be preserved
exactly** — the fingerprint in row 57 belongs to vertex 57, and any reordering silently corrupts
everything.

**`mesh_edge_graph()` (line 157)** — builds a map of which vertices are directly connected, with each
connection labelled by its length. This is the road network we walk to measure geodesic distance.

There is a genuinely subtle bug avoided here, and it is the best example in the codebase of
careful work:

```python
# An interior edge belongs to two faces, so (i, j) appears more than once.
# coo_matrix SUMS duplicate entries, which would double those edge weights
# and shrink every patch; networkx's add_weighted_edges_from (what MaSIF
# uses) overwrites instead. Keep one entry per ordered pair.
keep = np.unique(rowi * len(vertices) + rowj, return_index=True)[1]
```

Most edges are shared by two triangles, so each gets listed twice. The library used here *adds*
duplicates together, which would make every shared edge appear **twice as long** as it is. Patches
would come out too small, and nothing would crash — you would just get quietly wrong answers. The
line above removes the duplicates first. MaSIF's library overwrites rather than adds, so this
restores identical behaviour.

**`compute_patch_indices()` (line 181)** — the actual work:

```python
dist = dijkstra(graph, directed=False, indices=sources, limit=radius)
...
reached = np.flatnonzero(np.isfinite(d))
order   = np.argsort(d[reached], kind="stable")
out[src] = reached[order][:max_vertices]
```

**Dijkstra's algorithm** finds the shortest walking route from a starting vertex to every other.
`limit=radius` means "stop once you are further than 9 Å". Then: take everything reached, sort by
distance, keep the nearest 100. That is the patch. Repeated for every vertex, in batches of 512 to
stay within memory.

**`check_graph_weights()` (line 211) and `check_patch_indices()` (line 233)** — self-checks that
catch exactly the failure described above. For instance: the walking distance between two directly
connected vertices must never be *more* than the direct edge between them. If it is, the graph is
wrong.

```python
MASIF_SITE_RADIUS = 9.0
MASIF_SITE_MAX_VERTICES = 100
```

**The 9 Å surprise.** Phase 2 computed 12 Å patches. But MaSIF computes patches *twice*, at two
sizes, and uses them for different jobs: 12 Å feeds the fingerprint network, **9 Å is used for 3D
alignment**. I checked this against the real repository, and in `second_stage_alignment_nn.py` both
the binder patch (line 121) and the target patch (line 195) are read from the 9 Å directory. The
specification document says 12 Å and is simply wrong on this point. **The code is right. Do not
"fix" it.**

Since Phase 2 only ever ran the 12 Å version, there is no 9 Å data to load — which is the second
reason this file has to compute patches itself.

## 3.2 `phase4_prepare_inputs.py` — the starting line

Run this first. It reads the export, calls `masif_surface.py` to rebuild every patch list, and
decides which spots on the target to try binding at. Writes `binders.csv`, `target_centers.txt`,
`patch_indices/` and `prepare_report.json`, then prints the exact next command.

**Choosing where to bind is the weakest link in the whole stage**, so it is worth understanding.

MaSIF picks the target's binding spot from a file recording which parts of the surface are known to
touch a partner — because MaSIF's inputs are *pairs already stuck together*, so the answer is known.
We have a lone predicted peptide that has never been stuck to anything. That file does not exist,
and the related labels in our export are **all zeros**.

So the code falls back, in order of preference:

1. a spot you specify yourself (`--center-vertices`);
2. **the default** — the target vertices from Phase 3's own best-matching patch pairs
   (`centers_near_residues` and `read_shortlist_pairs`, lines 68 and 108). Phase 3 already has an
   opinion about where the action is; use it;
3. near residues you name (`--centers near-residues --residues A:19 A:23`) — use this when you
   actually know, e.g. the phosphate site;
4. spread out evenly over the surface, as a last resort.

It picks ten, and says so honestly in its own output:

```
note: the target .ply carries iface = 0 everywhere, so MaSIF's own centre rule cannot be used
chose the 10 best distinct target vertices of Phase 3's shortlist_patches.csv
centres: 583, 48, 475, 412, 3, 347, 567, 85, 122, 318
```

This is a guess. An informed one, but a guess, and it is the biggest assumption in Phase 4.

## 3.3 `phase4_align_rescore.py` — the main program

### Stage 1: shortlist by fingerprint — `descriptor_shortlist()`, line 258

```python
for c in centers:
    for b in binders:
        d = np.linalg.norm(b["desc_arr"] - target_desc[c], axis=1)
```

For each of our ten candidate spots, compare its inverted fingerprint against every patch of every
binder, and keep the best K. Cheap filtering before the expensive 3D work.

One deliberate change from the original, explained in the code's own comment: MaSIF has exactly one
target spot and takes the best K overall. With ten spots, taking the best K overall would let one
lucky spot crowd out the other nine entirely. So **each spot gets its own K**, because each spot is
a separate hypothesis about where binding happens and all ten deserve a hearing.

### Stage 2: cut the two patches — `get_patch()`, line 202

```python
pts = pts + outward_shift * nrm     # push points 0.25 A outward
if flip:
    nrm = -nrm                      # flip the target's normals
```

Two small but essential tricks, both copied from MaSIF:

- **Push every point 0.25 Å outward** along its normal. Two surfaces pressed together would otherwise
  overlap slightly and confuse the fitting; nudging them apart gives a bit of breathing room.
- **Flip the target's normals** to point *inward*. Both surfaces' arrows normally point outward, away
  from their own molecule. When two surfaces face each other, "out" for one is "towards" the other.
  Flipping one set means that **a good fit has both arrows pointing the same way**, so agreement is
  simply measurable as a number near +1. Without this, the test would be backwards.

### Stage 3: rough fit — `ransac_align()`, line 68

```python
checkers = [
    reg.CorrespondenceCheckerBasedOnEdgeLength(0.9),
    reg.CorrespondenceCheckerBasedOnDistance(1.5),
    reg.CorrespondenceCheckerBasedOnNormal(np.pi / 2),
]
```

RANSAC tries 2,000 random three-point guesses. The three checkers throw out obviously silly guesses
cheaply, before wasting time scoring them:

- **edge length 0.9** — the triangle formed by the three points must be roughly the same size on both
  surfaces; a big triangle cannot correspond to a small one.
- **distance 1.5** — after the proposed move, matched points must end up within 1.5 Å.
- **normal π/2** — the surfaces must not be facing more than 90° apart, i.e. not back to back.

All three values are MaSIF's own, verified against the repository.

**One honest divergence.** Open3D, the geometry library, changed its interface between versions. The
original passed `max_validation=500`; the modern version wants a *confidence* value instead, and
there is no exact translation. The code assumes `0.999` and flags it:

```python
# NOTE: new API has 'mutual_filter' and its 2nd criteria arg is a
# confidence, not the old 'max_validation=500'. Assumption: 0.999.
```

This is the one numerical difference that could genuinely shift results. It is labelled rather than
hidden, which is the right thing to do.

### Stage 4: polish — `icp_refine()`, line 86

Starts from RANSAC's answer and nudges it to a local best fit, using **point-to-plane** ICP:
distance is measured to the surrounding *surface*, not to the nearest single point, which slides
more naturally along a smooth surface.

### Stage 5: score it — `NumpyScoreNN` (line 94) and `compute_nn_score()` (line 126)

For each of up to 200 point pairs, three numbers:

```python
feats = np.stack([1.0 / nn_dists, 1.0 / desc_dists, normal_dp], axis=1)
```

1. **1 ÷ distance to the nearest target point** — closer is better, so inverting makes bigger = better.
2. **1 ÷ fingerprint difference** — chemically better matched, bigger = better.
3. **dot product of the normals** — are the surfaces facing each other? Near +1 is good (this is where
   the earlier flip pays off).

Two safety floors:

```python
nn_dists   = np.maximum(nn_dists,   0.5)    # stop 1/tiny exploding
desc_dists = np.maximum(desc_dists, 1e-6)   # the original has no floor; 1/0 -> infinity
```

The second is a small improvement on the original: a perfect fingerprint match would divide by zero
and produce infinity, poisoning everything downstream.

Those 200×3 numbers go into the pretrained scoring network, which returns a number between 0 and 1 —
how much it looks like a real interface. The implementation is pure numpy:

```python
h = h @ k + b                                # conv with kernel size 1 == per-point dense layer
h = g * (h - m) / np.sqrt(v + self.EPS) + be # batch normalisation
h = np.maximum(h, 0.0)                       # ReLU: negatives become zero
...
h = h.mean(axis=1)                           # average over all 200 points
```

Six such layers, then averaging, then shrinking layers 128→64→32→16→8→4→2, then softmax to turn the
final two numbers into probabilities. Rewriting it in numpy means **TensorFlow is not needed to run
Phase 4**, which removes a heavy and fragile dependency. It was verified against the original: the
largest disagreement on random inputs was **0.000000057**. It is the same network.

### Stage 6: write it out

`transform_pdb()` (line 230) applies the final 4×4 matrix to every atom and writes a moved copy, so
you can open the result and look at it. `contacts_and_clashes()` (line 187) counts how many atom
pairs are touching (within 4.5 Å) and how many are impossibly overlapping (under 2.0 Å). **These are
reported but never used for ranking** — they are there so a human can spot a nonsense pose, such as
one with no contacts at all, or one driven straight through the peptide.

Outputs: `phase4_ranked.csv`, `phase4_transforms.json`, and `poses/rankNNN_<binder>.pdb`.

## 3.4 The checking scripts

**`phase4_positive_control.py`** — the honesty check, and the most important file here. We know what
the real 1YCR answer looks like, so it compares our placements against the crystal structure.
`kabsch()` (line 75) implements the standard mathematical method for finding the best possible
overlay of two sets of points, and `align_by_sequence()` (line 90) matches up residues first, since
the predicted peptide and the crystal one are numbered differently.

**`phase4_probe_true_site.py`** — the diagnostic that distinguishes two very different failures:
*did we never consider the right answer*, or *did we consider it and score it badly?* It scores the
known-correct placement directly. Different diseases, different cures.

**`selftest_synthetic.py`** — invents a target surface, a binder that genuinely fits it, moves it by
a secret random amount, and adds three random decoys. Then checks the program finds the real one and
undoes the secret movement. It does: true binder scores 1.000, decoys at most 0.021, movement
recovered to 0.67 Å.

> **This proves the code is correct. It proves nothing about biology.** The surfaces are invented.
> It must never be presented as evidence that the pipeline finds real binders.

**`convert_score_weights.py`** — a one-off that converted MaSIF's trained network into the `.npz`
file. Already done; you should never need it. It is the only thing here that needs TensorFlow.

---

# Part 4: Reading the data

`phase2_3_export/` is Phases 1–3's output *and* Phase 4's input.

| Where | What is in it |
|---|---|
| `phase1_predicted/` | the Phase 1 predicted peptide |
| `source_pdbs/` | the nine downloaded binder structures |
| `data_preparation/01-benchmark_surfaces/` | the `.ply` meshes — the surfaces |
| `data_preparation/01-benchmark_pdbs/` | the structures, positioned to match those surfaces |
| `data_preparation/04b-precomputation_12A/` | the 12 Å patch data for the fingerprint network |
| `data_preparation/descriptors/` | the 80-number fingerprints. `1YCR_A/p1_desc_flipped.npy` is the inverted target — **already flipped** |
| `shortlist.csv`, `shortlist_patches.csv` | Phase 3's answers |
| `reference/1YCR_real.pdb` | the real crystal structure. **Used only for checking, never as an input to the method** |
| `phase4_inputs/`, `phase4_out_1YCR/` | Phase 4's inputs and results |

`.npy` and `.ply` are not readable in Notepad. To peek at a fingerprint file:

```python
import numpy as np
d = np.load("phase2_3_export/data_preparation/descriptors/1YCR_A/p1_desc_flipped.npy")
print(d.shape)   # (592, 80) -> 592 vertices, 80 numbers each
```

---

# Part 5: What is broken, honestly

If you take one thing from this document, take this part.

### The positive control fails

MDM2 is the known binder. Phase 4 ranks it 3rd of 9 — which looks encouraging — but **it puts it in
completely the wrong place**. Its best placement is 30.1 Å away from the true binding mode, and the
closest placement among all 1,000 is 14.2 Å. The accepted threshold for "correct" is 5 Å.

**Why**, and this is diagnosed rather than guessed: the binder library uses untrimmed, full-length
AlphaFold models. MDM2's floppy tail, residues 197–205, sits in the exact pocket where our peptide
should bind. The true binding site is **not on the surface Phase 4 was given**, so no amount of
searching could have found it.

The alignment code is fine. The inputs are wrong. The fix is to trim the scaffolds down to their
structured cores and re-run Phases 2–3 — which needs Docker.

### The rebuilt patch lists have never been verified

`masif_surface.py` recomputes something MaSIF would normally produce. It follows MaSIF's algorithm,
has internal self-checks, and handles the duplicate-edge trap correctly. But it has **never been
compared against MaSIF's real output**, because that needs the Docker image. Every Phase 4 number
rests on these lists.

### Other things to carry into any write-up

- **The library is nine proteins**, not the large screening database the specification describes. Two
  of the ten (p300, CBP) failed to build surfaces at all.
- **The binding spot is a guess** — an informed one from Phase 3, but a guess.
- **The scoring network was trained on big protein-protein interfaces.** Ours is a short peptide with
  a phosphate. Nobody has tested whether the network behaves sensibly there.
- **A short peptide is floppy.** We treat one predicted snapshot as "the" shape.
- **The synthetic self-test is about code, not biology.**
- **The spec's 12 Å / 200-point figure for Phase 4 is wrong**; 9 Å / 100 is correct.

### What to do first

Install Docker. Items 1–5 of the change list in the audit all depend on it, and until the control
passes, no result here supports a claim about ranking real binders.

---

# Part 6: Running it

Phases 1–3 need Docker, an API key and internet, and **cannot run on this machine**.

Phase 4 runs today.

**First, the thing that will trip you up.** Do not type bare `python`. On this machine it is either
not on the PATH at all, or it resolves to a system Python 3.10 that does not have the packages Phase 4
needs — so it fails either way, just with a different error. There is a prepared environment at
`C:\Users\visha\.venvs\phase4` with the right Python (3.13.9) and the right packages, and you call it
by its full path:

```powershell
cd C:\Users\visha\OneDrive\Desktop\bio\pipeline_final\phase4
```

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" phase4_prepare_inputs.py --export-dir ..\phase2_3_export
```

The `&` is PowerShell's "run this program" symbol, needed because the path has spaces in it elsewhere
and because PowerShell otherwise treats a quoted string as just text.

If you would rather type `python` normally, activate the environment once per terminal window:

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\Activate.ps1"
```

After that, plain `python` means the right Python for as long as that window stays open. You will see
`(phase4)` appear at the start of your prompt, which is how you know it worked.

**Second thing.** `phase4_prepare_inputs.py` finishes by printing the next command to run. That printed
command has two problems: it begins with bare `python`, and it is spread over several lines ending in
`\`. A trailing `\` means "continued on the next line" in a Linux shell, but means nothing in
PowerShell, which will simply error. So join it into one line and swap in the interpreter path:

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" phase4_align_rescore.py --target-ply ..\phase2_3_export\data_preparation\01-benchmark_surfaces\1YCR_A.ply --target-desc ..\phase2_3_export\data_preparation\descriptors\1YCR_A\p1_desc_flipped.npy --target-indices ..\phase2_3_export\phase4_inputs\patch_indices\1YCR_A_list_indices.npy --target-pdb ..\phase2_3_export\data_preparation\01-benchmark_pdbs\1YCR_A.pdb --manifest ..\phase2_3_export\phase4_inputs\binders.csv --centers-file ..\phase2_3_export\phase4_inputs\target_centers.txt --score-weights score_nn_weights.npz --out phase4_out
```

Both of these were run from `pipeline_final\phase4` on 2026-11-28 and work exactly as written.
The package list, if you ever need to rebuild the environment, is `requirements-phase4.txt`.

For how our version differs from the original MaSIF — the repository and the paper — see
`COMPARISON_vs_MaSIF.md`.
