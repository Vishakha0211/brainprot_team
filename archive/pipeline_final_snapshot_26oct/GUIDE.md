# Pipeline guide: Phases 1 to 4

Written 2026-11-28. This folder is a trimmed copy of the working `bio` folder, holding only
what Phases 1 to 4 need and produce. Nothing here was edited — the files are copies, and the
layout is deliberately identical to the original so that every command in the write-ups still
works unchanged.

**Read this first if you have never seen the pipeline.** It explains what each code file is, what
it reads, what it writes, and where it sits in the order. The science behind it is in
`Study_Guide_Phases_1-5.md`; the specification it is built against is the `.docx`.

**If you are learning this from zero, start with `LEARNING_PATH.md` instead** — eleven lessons that
work through the pipeline in its own order, with a command to run and something to look at at each
step. Come back here as the reference once you have been through it.

---

## The pipeline in one pass

We want a molecule that grabs one specific peptide, so it can be fixed to an ELISA plate and used
to measure that peptide in blood. Rather than making thousands of candidates in a lab, we search
on a computer:

1. **Phase 1** predicts the target peptide's 3D shape from its sequence.
2. **Phase 2** turns that structure into a surface mesh annotated with geometric and chemical features.
3. **Phase 3** converts surface patches into 80-number fingerprints, inverts the target's, and finds
   binder scaffolds whose fingerprints are closest.
4. **Phase 4** takes those shortlisted candidates, physically fits each one onto the target in 3D,
   and scores how well the two surfaces complement each other.

Phase 5 (docking) is **not** in this folder. It has not been built.

---

## Which file does what

### Phases 1 to 3 — `Pipeline.py`

One script, about 3,300 lines, containing all of Phases 1 to 3. It is the file that produced
`phase2_3_export/`.

| Its step | Functions | What it does | Needs |
|---|---|---|---|
| 1 | `analyze_pdb`, `get_entities`, `get_sequence_and_ptm` | reads an RCSB entry, splits peptide from binder, pulls the sequence and any modified residues | internet |
| 1 | `run_esmfold2` (line 339) | folds the peptide sequence, modifications included, with ESMFold2 | `ESM_API_KEY`, internet |
| 1 | `use_alphafold_binder`, `download_alphafold_library` (line 2362) | fetches the AlphaFold models that make up the binder library | internet |
| 2 | `validate_peptide_structure` | checks the predicted peptide, including that a phosphate is complete | — |
| 2 | `masif_protonate` (line 1202) | `reduce` with a hand-written SEP dictionary, then places missing backbone N-H geometrically | Docker |
| 2 | `masif_build_surface` (line 1845) | MSMS surface, then PyMesh mesh regularisation | Docker |
| 2 | `masif_compute_features` (line 1946) | hydrogen bonds, hydropathy, APBS electrostatics, with SEP patched into pdb2pqr | Docker |
| 2 | `masif_extract_patches` (line 2043) | MaSIF's `04-masif_precompute.py masif_ppi_search`, the 12 Å patches | Docker |
| 3 | `masif_compute_descriptors` (line 2118) | the pretrained MaSIF-search network, 80 numbers per vertex | Docker |
| 3 | `masif_invert_target` (line 2190) | uses MaSIF's own `p1_desc_flipped.npy` for the target | — |
| 3 | `masif_build_library` (line 2446), `masif_search` (line 2555) | the same treatment for every binder, then the nearest-descriptor search | Docker |
| — | `export_for_phase4` (line 3000) | packs everything Phase 4 needs into a folder | — |

**Every MaSIF step runs inside the `pablogainza/masif:latest` Docker image.** `run_masif_docker`
(line 1096) bind-mounts only the output directory into the container, so there is no local copy of
the MaSIF source to install — the image carries it. Docker is **not installed on this machine**,
so Phases 1 to 3 cannot be re-run here. They were run elsewhere, and `phase2_3_export/` is the result.

Host-side packages are in `requirements-phases1-3.txt`.

### Phase 4 — the `phase4/` folder

Adapted from MaSIF's own `second_stage_alignment_nn.py` and `alignment_utils_masif_search.py`
(Gainza & Sverrisson et al., LPDI-EPFL, Apache 2.0). Runs on plain Python — no Docker, no TensorFlow.
Packages are in `requirements-phase4.txt`.

Run them in this order:

| # | File | What it is | Reads | Writes |
|---|---|---|---|---|
| 1 | `phase4_prepare_inputs.py` | **start here.** Reads the Phase 2/3 export, rebuilds the patch index lists the export leaves out, and picks the target vertices to try binding at | `phase2_3_export/` | `phase2_3_export/phase4_inputs/` — `binders.csv`, `target_centers.txt`, `patch_indices/`, `prepare_report.json`. Prints the exact next command to run |
| 2 | `phase4_align_rescore.py` | **the Phase 4 program.** Shortlists binder patches by descriptor distance, aligns each with RANSAC then ICP, and scores the fit with the pretrained 1D CNN | `phase4_inputs/`, the export's surfaces and descriptors | `phase4_out_1YCR/` — `phase4_ranked.csv`, `phase4_transforms.json` (4×4 matrices), `poses/rankNNN_<binder>.pdb` |
| — | `masif_surface.py` | a library, not a script. MaSIF `.ply` reader plus a re-implementation of MaSIF's geodesic patch lists. Imported by the two above | `.ply` meshes | nothing directly |
| — | `score_nn_weights.npz` | the pretrained MaSIF scoring network, already converted. Loaded by `phase4_align_rescore.py` | — | — |
| — | `convert_score_weights.py` | one-off that produced the `.npz` from MaSIF's TensorFlow checkpoint. **You should not need to run this.** Needs TensorFlow | MaSIF checkpoint | `score_nn_weights.npz` |
| 3 | `phase4_positive_control.py` | the honesty check: compares where Phase 4 placed a known binder against the real crystal complex | `phase4_out_1YCR/`, `phase2_3_export/reference/1YCR_real.pdb` | `positive_control.json` |
| — | `phase4_probe_true_site.py` | diagnostic. Scores the *correct* placement directly, which separates "we never shortlisted it" from "we shortlisted it and scored it wrong" | the export, the reference complex | `phase4_probe_true_site/probe_true_site.json` |
| — | `selftest_synthetic.py` | end-to-end test on invented surfaces. Runs with no MaSIF output present, so it checks the code, never the biology | nothing | console output |

`PHASE4_README.md` documents every parameter and every deliberate difference from MaSIF's original.
`PHASE4_RESULTS_1YCR.md` holds the real run and its diagnosis. Read both before changing anything.

---

## The data

`phase2_3_export/` is the output of Phases 1 to 3 **and** the input to Phase 4. Its own
`README.md` was written by the pipeline itself.

| Path | What it holds |
|---|---|
| `phase1_predicted/` | the Phase 1 ESMFold peptide, `1YCR_peptide_predicted.pdb` |
| `source_pdbs/` | the nine AlphaFold binder scaffolds the library was built from |
| `data_preparation/01-benchmark_surfaces/` | the annotated surface meshes (`.ply`), target and binders. `1YCR_A.ply` has 592 vertices |
| `data_preparation/01-benchmark_pdbs/` | protonated chain PDBs, in the same coordinate frame as the surfaces |
| `data_preparation/04b-precomputation_12A/` | MaSIF's 12 Å precomputation, which feeds the descriptor network |
| `data_preparation/descriptors/` | the 80-column fingerprints. `1YCR_A/p1_desc_flipped.npy` is the **inverted** target — already flipped, do not negate it again |
| `shortlist.csv`, `shortlist_patches.csv` | Phase 3's output: nine binders ranked, and 1,500 patch pairs |
| `search_results_1YCR_A.csv`, `search_pairs_1YCR_A.csv` | the raw descriptor-distance search |
| `reference/1YCR_real.pdb` | the real crystal complex, used only to check an alignment. **Not an input to the method** |
| `phase4_inputs/`, `phase4_out_1YCR/`, `phase4_probe_true_site/` | Phase 4's inputs and results |

`structures/` holds the Phase 1 output in its original location; `1YCR_peptide_predicted.pdb` also
sits inside the export, so the two are duplicates of the same result.

---

## How to run Phase 4 end to end

**Use the venv interpreter by its full path.** Do not type bare `python`: on this machine it either
is not on the PATH at all, or resolves to a system Python 3.10 that does not have numpy, scipy or
open3d installed. Either way it fails.

From inside `phase4/`:

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" phase4_prepare_inputs.py --export-dir ..\phase2_3_export
```

Or activate the environment once, after which plain `python` works for the rest of that window:

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\Activate.ps1"
```

`phase4_prepare_inputs.py` then prints the `phase4_align_rescore.py` command to run next. **Two
things to fix in what it prints**: it starts with bare `python`, and it is split across lines with
a trailing `\`, which is shell continuation and means nothing to PowerShell. Put it on one line and
use the interpreter path:

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" phase4_align_rescore.py --target-ply ..\phase2_3_export\data_preparation\01-benchmark_surfaces\1YCR_A.ply --target-desc ..\phase2_3_export\data_preparation\descriptors\1YCR_A\p1_desc_flipped.npy --target-indices ..\phase2_3_export\phase4_inputs\patch_indices\1YCR_A_list_indices.npy --target-pdb ..\phase2_3_export\data_preparation\01-benchmark_pdbs\1YCR_A.pdb --manifest ..\phase2_3_export\phase4_inputs\binders.csv --centers-file ..\phase2_3_export\phase4_inputs\target_centers.txt --score-weights score_nn_weights.npz --out phase4_out
```

Both commands above were run from `pipeline_final\phase4` on 2026-11-28 and work as written. The
numbers from the real full run are in `PHASE4_RESULTS_1YCR.md`.

Phases 1 to 3 cannot be run here at all until Docker is installed.

---

## Figures

`figures/` holds six PNGs generated from the real Phase 4 output, plus a `README.md`
explaining what they do and do not establish, and `view_poses.pml` for PyMOL. Regenerate with:

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" visualise_results.py
```

`fig4_control_failure.png` and `fig6_placement_vs_crystal.png` are the two that show the control
failing. **Do not present fig1, fig2 or fig3 without them** — on their own they look like a working
ranking, and the ranking has never been shown to be right.

## Caveats you must carry into any write-up

These are not nitpicks. Two of them mean no current result can be used as evidence that the
pipeline ranks real binders.

1. **The 1YCR positive control fails.** MDM2, the known binder of this target, places best at rank 5
   of 1,000 with an interface RMSD of 30.1 Å, and the closest placement anywhere is 14.2 Å against
   MaSIF's own 5 Å threshold. The cause is diagnosed, not guessed: the binder library uses
   **untrimmed full-length AlphaFold models**, so MDM2's disordered residues 197-205 sit in the very
   cleft the p53 peptide should occupy, and the true interface is not on the surface Phase 4 is
   given. The alignment code is sound; the inputs are wrong. Fixing it needs Docker, trimmed
   scaffolds, and a re-export. See `PHASE4_RESULTS_1YCR.md`.
2. **The rebuilt patch index lists have never been cross-checked.** The export leaves out
   `p1_list_indices.npy`, so `masif_surface.py` recomputes it from the meshes using MaSIF's own
   algorithm (Dijkstra over mesh edges, sorted by geodesic distance, closest 100 within 9 Å).
   It has internal checks, but comparing it against MaSIF's real output needs the Docker image,
   which is not installed. Phase 4's numbers rest on these lists.
3. **The alignment patches are 9 Å / 100 points, not 12 Å / 200.** MaSIF computes patches twice, and
   its second stage reads the 9 Å set for both target and binders; the 12 Å set feeds the descriptor
   network only. The specification `.docx` says 12 Å and is wrong on this point. The code is right —
   do not "correct" it.
4. **The target binding site is a judgement call.** A lone predicted peptide has no interface labels
   (`p1_iface_labels.npy` is all zeros, `p1_sc_labels.npy` is never produced), so the ten vertices in
   `target_centers.txt` come from Phase 3's own best descriptor pairs. This is the biggest unforced
   assumption in the stage.
5. **The binder library is nine proteins, not a screening library.** The specification describes a
   large database of macrocycles, affimers and engineered scaffolds. What exists is nine full-length
   human proteins, p300 and CBP having failed to build surfaces. Treat every ranking as a proof of
   concept.
6. **`selftest_synthetic.py` passing proves only that the code works.** It runs on invented surfaces.
   It is not evidence about real binders, and should not be presented as such.
7. **The scorer was trained on protein-protein interfaces.** Its behaviour on short peptides and on
   phosphorylated residues is untested.

---

## What was deliberately left out of this folder

The decks, the superseded earlier scripts, the exploratory LightDock docking work, the unexplained
PDFs, the committed virtual environment, and the Phase 5 planning documents. All of it is still in
the parent `bio` folder; nothing was deleted to build this.

`masif-master/` was also left out. It is the upstream MaSIF repository that Phase 4 was adapted from
and that every parameter claim is cited to, but it is a 395 MB reference, not a runtime dependency —
the Docker image carries the code that actually executes. Pull it from
https://github.com/LPDI-EPFL/masif if you need to check a claim against the original.
