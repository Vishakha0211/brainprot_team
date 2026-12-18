# How our pipeline differs from MaSIF — the paper and the repository

Written 2026-11-28. Every claim about MaSIF below was checked against the actual source in
`masif-master/`, with file and line given, not recalled from memory.

---

## 1. First: the "10 October" paper is MaSIF's own paper

`10 october.pdf` in the parent `bio` folder is a scan with no text layer, which is why it looked
unidentifiable at first. Its embedded metadata settles it:

```
Title  -> Deciphering interaction fingerprints fr...surfaces using geometric deep learning
Author -> Vishakha Arekar
Created-> D:20261010121601+05'30'        (10 October 2026, 12:16)
```

That is **Gainza, Sverrisson et al., "Deciphering interaction fingerprints from molecular surfaces
using geometric deep learning", Nature Methods (2020)** — the paper that introduced MaSIF. The
figures inside match: protein cartoons with bound ligands, and electrostatic surfaces with binding
footprints outlined in green.

**So the paper and the repository are the same question.** The paper is not a rival approach we
should compare ourselves against. It is the description of the engine sitting inside our Phases 2,
3 and 4. The honest question is not "how is our method different from theirs" but **"how faithfully
are we using theirs, and where have we departed from it?"**

---

## 2. The one-paragraph answer

MaSIF is a general method with three demonstration applications. We use one of them
(**MaSIF-search**) as the engine for the middle of a five-phase ligand-discovery pipeline, and we
wrap it in things MaSIF never had: AI structure prediction at the front, phosphate-aware chemistry
throughout, and a docking stage at the back. Inside MaSIF's own territory we reuse the pretrained
networks unchanged and keep its parameters exactly. The departures are a handful of small, labelled
engineering changes — **plus one large scientific one: MaSIF was built and validated on
experimentally determined structures of molecules already stuck together, and we apply it to a
predicted lone peptide that has never been stuck to anything.** That difference, not any code
change, is what the failing control is really about.

---

## 3. What MaSIF is, in its own words

From `masif-master/README.md`:

> MaSIF is a proof-of-concept method to decipher patterns in protein surfaces important for specific
> biomolecular interactions.

It decomposes a surface into overlapping radial patches, assigns geometric and chemical features to
each point, and learns a descriptor per patch. The repository ships three applications:

| MaSIF application | What it does | Do we use it? |
|---|---|---|
| **MaSIF-site** | predicts which parts of a surface are likely binding sites | **No** — and not using it costs us, see §6 |
| **MaSIF-ligand** | predicts which small molecule a pocket binds | No |
| **MaSIF-search** | finds complementary surface patches between proteins | **Yes — this is our Phases 2–4** |

Note the authors' own words: **proof of concept**. MaSIF does not claim to be a production
discovery tool, and neither should we.

---

## 4. What we reuse, unchanged

These are not reimplementations. The real MaSIF code runs, inside the
`pablogainza/masif:latest` Docker image:

| Reused | Where it runs | Our caller |
|---|---|---|
| Surface generation (MSMS + PyMesh regularisation) | Docker | `Pipeline.py:1845` |
| The five surface features, incl. APBS electrostatics | Docker | `Pipeline.py:1946` |
| Patch precomputation, `04-masif_precompute.py masif_ppi_search` | Docker | `Pipeline.py:2043` |
| **The pretrained descriptor network** (MaSIF-search) | Docker | `Pipeline.py:2118` |
| The descriptor inversion, via MaSIF's own `p1_desc_flipped.npy` | Docker | `Pipeline.py:2190` |
| **The pretrained second-stage scoring network's weights** | converted once to `.npz` | `phase4/convert_score_weights.py` |

We trained nothing. Both neural networks are the authors' own, with their own weights.

Our Phase 4 parameters were checked one by one against
`masif-master/source/masif_ppi_search/alignment_utils_masif_search.py` and
`second_stage_alignment_nn.py`, and every one matches:

| Parameter | MaSIF | Ours |
|---|---|---|
| Alignment patch radius / size | 9.0 Å / 100 points (`masif_opts["site"]`, `masif_opts.py:52-54`) | same (`masif_surface.py:54-55`) |
| Descriptor patch radius / size | 12.0 Å / 200 points (`masif_opts.py:28-29`) | same |
| Outward shift of patch points | 0.25 Å (`alignment_utils:105`) | same (`phase4_align_rescore.py:202`) |
| Target normals flipped | yes (`alignment_utils:123`) | same |
| RANSAC correspondence checkers | edge 0.9, distance 1.5, normal π/2 (`alignment_utils:173-175`) | same (`phase4_align_rescore.py:70-72`) |
| RANSAC point correspondences | 3 | same |
| ICP | point-to-plane, 1.0 Å (`alignment_utils:181`) | same (`phase4_align_rescore.py:86`) |
| Scoring features | 1/distance (floor 0.5), 1/descriptor distance, normal dot product | same (`phase4_align_rescore.py:138`) |
| Scoring point cap | 200 | same |
| Target descriptor used | `p1_desc_flipped.npy` (`second_stage:147`) | same |

---

## 5. What we reimplemented, and why

| Reimplemented | Why | Fidelity |
|---|---|---|
| **The scoring network**, in numpy (`NumpyScoreNN`, `phase4_align_rescore.py:94`) | so Phase 4 runs without TensorFlow — a heavy, fragile dependency | **Verified**: max difference from the original Keras model on random inputs is **5.7e-8**. Same network |
| **The patch index lists** (`masif_surface.py`) | the export omitted `p1_list_indices.npy` and MaSIF cannot be re-run here (no Docker) | Same algorithm as `compute_polar_coordinates.py`; **scipy's Dijkstra instead of networkx's**. Internal self-checks only — **never compared against MaSIF's real output** |
| **The `.ply` reader** (`masif_surface.py:64`) | MaSIF's `.ply` carries extra per-vertex columns that standard readers mangle, and vertex order must be preserved exactly (descriptor row *i* belongs to vertex *i*) | Also returns faces, which the patch rebuild needs |
| **The second-stage driver** (`phase4_align_rescore.py`) | the original loops over a benchmark list and requires the known partner chain; we have one target and a manifest | Same stages in the same order |

One subtlety inside the patch rebuild is worth naming, because it is where a silent error could
have crept in. MaSIF builds its mesh graph with networkx, which **overwrites** a duplicate edge.
The scipy sparse matrix we use **sums** duplicates. Since every interior mesh edge belongs to two
triangles, every shared edge would have come out twice its true length, every patch would have been
too small, and nothing would have crashed. `mesh_edge_graph()` (`masif_surface.py:167-175`)
de-duplicates first, and `check_graph_weights()` tests for exactly this failure. Handled — but it
illustrates why the lists still need checking against the real thing.

---

## 6. Where behaviour could genuinely diverge

Ranked by how much they could move a result.

**1. Open3D's changed RANSAC interface.** The original passes `max_validation=500`; modern Open3D
replaced that with a *confidence* value and there is no exact translation. We assume `0.999`
(`phase4_align_rescore.py:77`, flagged in a code comment, exposed as `--confidence`). This is the
one numerical difference that could shift which pose wins. RANSAC is random anyway, so results
should be repeated with several `--seed` values.

**2. We never ran MaSIF-site, so the 9 Å patches do not exist.** MaSIF's second stage reads the 9 Å
precomputation for both target and binder (`second_stage_alignment_nn.py:121` and `:195`). Phase 2
only ran `masif_ppi_search`, which produces the 12 Å set. That is *why* `masif_surface.py` has to
rebuild patches at all. If the pipeline is re-run, running `04-masif_precompute.py masif_site` as
well would remove this whole category of risk.

**3. The target patch centre.** MaSIF takes it from `p1_sc_labels.npy`, the shape-complementarity
labels (`second_stage_alignment_nn.py:157-158`):

```python
sc_labels = np.load(... "p1_sc_labels.npy")
center_point = np.argmax(np.median(np.nan_to_num(sc_labels[0]), axis=1))
```

Those labels exist **only because MaSIF's inputs are pairs of chains already bound together** — the
answer is in the input. A lone predicted peptide has no partner, so the file is never produced, and
our export's `p1_iface_labels.npy` are all zeros. We substitute Phase 3's own best descriptor pairs.
This is the single biggest methodological departure in Phase 4, and it is a heuristic standing in
for ground truth.

**4. No random pre-rotation.** The original randomly rotates each binder first
(`get_center_and_random_rotate`, `second_stage_alignment_nn.py:250`) purely to demonstrate that
RANSAC recovers the pose. We dropped it as unnecessary. This makes our run *easier* than the
original's, not harder — worth stating plainly rather than presenting our setup as equally
demanding.

**5. Stage-1 shortlisting is per-centre.** MaSIF has exactly one target centre and takes the best K
over the whole library. We have ten centres, so each gets its own K
(`descriptor_shortlist`, `phase4_align_rescore.py:258`). Without this, one lucky centre would crowd
the other nine out entirely. A deliberate change, forced by having several centres instead of one.

**6. A descriptor-distance floor of 1e-6.** The original computes `1/d` with no floor, so an exact
fingerprint match gives infinity. Ours floors it (`phase4_align_rescore.py:134`). A small
improvement, not a fidelity loss.

**7. Contacts and clashes are reported.** Heavy-atom pairs within 4.5 Å and under 2.0 Å, per pose
(`contacts_and_clashes`, `phase4_align_rescore.py:187`). Additional to MaSIF, and **never used for
ranking** — purely so a human can spot a nonsense pose.

---

## 7. The difference that actually matters

Everything in §6 is engineering. This one is scientific, and it is the reason the 1YCR control
fails.

| | MaSIF | Ours |
|---|---|---|
| Where structures come from | **Experimentally determined**, from the PDB | **Predicted** — ESMFold for the target, AlphaFold for the binders |
| State of the structures | Chains taken from **complexes already bound together** | A lone peptide and nine unbound full-length proteins |
| Is the binding site known? | Yes — it is in the input, as interface and shape-complementarity labels | **No.** All our interface labels are zero |
| Target type | Protein-protein interfaces, typically large and well-structured | A ~13-residue floppy peptide, possibly phosphorylated |
| Library size | Thousands of patches from a large benchmark | **Nine proteins** |
| Modified residues | Not handled; no notion of `SEP` | Hand-patched through `reduce`, `pdb2pqr` and APBS so the phosphate survives |

The last row is our genuine addition beyond MaSIF, and the fourth row is the risk nobody has
measured: **the scoring network was trained on protein-protein interfaces, and we are asking it
about a short phosphopeptide.** Nothing establishes that it behaves sensibly there.

Rows two and three are what sank the control. MaSIF's surfaces are of proteins caught in the act of
binding, so the binding site is necessarily exposed on the surface it analyses. Our MDM2 model is a
full-length AlphaFold prediction whose disordered tail (residues 197–205) lies across the very
pocket the peptide should occupy. **The true interface is not present on the surface we hand to
Phase 4.** No alignment algorithm, faithful or not, can find a site that is not there.

This is also why the failure is *not* evidence that MaSIF does not work, and not evidence that our
port is broken. It is evidence that our inputs are wrong.

---

## 8. What is outside MaSIF entirely

MaSIF has nothing to say about these; they are ours, and they inherit none of MaSIF's validation:

- **Phase 1** — ESMFold structure prediction, and fetching an AlphaFold scaffold library.
- **Phosphate handling** — the SEP dictionary for `reduce`, the stand-in residue trick for
  `pdb2pqr`, and the charge rebalancing in `patch_pqr_for_ptm` (`Pipeline.py:1458`).
- **Phase 5** — docking. Not built.
- **The positive control and probe scripts** — MaSIF benchmarks over a known set; we check one known
  complex and diagnose why it fails.

---

## 9. If someone asks "so is this just MaSIF?"

The fair answer: *the surface and fingerprint engine is MaSIF, used faithfully and with its own
pretrained weights. The pipeline around it is not.* We added predicted structures at the front,
phosphate-aware chemistry throughout, a single-target alignment stage where the original needed a
known partner, and a docking stage at the back that does not exist yet.

The fair caveat, in the same breath: **we have not yet reproduced a known answer.** Until the 1YCR
control passes, the correct description is "a faithful port of MaSIF-search, wired into a discovery
pipeline, not yet validated on a real complex."

---

## 10. Checking any of this yourself

The repository is at `..\masif-master\` (left out of this folder as a 395 MB reference, not a
runtime dependency — the Docker image carries the code that actually runs). Upstream:
https://github.com/LPDI-EPFL/masif

The three files worth reading, in this order:

1. `source/default_config/masif_opts.py` — every radius and size, including the 9 Å versus 12 Å
   distinction the specification document gets wrong.
2. `source/masif_ppi_search/second_stage_alignment_nn.py` — the script our Phase 4 is adapted from.
3. `source/masif_ppi_search/alignment_utils_masif_search.py` — the RANSAC, ICP and scoring details.
