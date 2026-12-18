# Phase 4: alignment and rescoring — what this is, what was run, what it showed

Adapted from `masif-master/source/masif_ppi_search/second_stage_alignment_nn.py` and
`alignment_utils_masif_search.py` (MaSIF, Gainza & Sverrisson et al., LPDI-EPFL, Apache 2.0).

Phases 1 to 3 now exist for real (`../Pipeline.py`) and have been run; their output is in
`../phase2_3_export/`. This file was rewritten on 2026-11-28 accordingly: the earlier version
described a stage that had only ever seen made-up surfaces.

## Files

| File | What it is |
|---|---|
| `phase4_prepare_inputs.py` | **start here**: reads the Phase 2/3 export, rebuilds the missing patch index lists, writes the binder manifest and the target centres |
| `phase4_align_rescore.py` | the Phase 4 program: one target + binders -> RANSAC + ICP + CNN rescoring -> ranked placements with transforms and moved PDBs |
| `masif_surface.py` | MaSIF `.ply` reader and a re-implementation of MaSIF's geodesic patch lists |
| `phase4_positive_control.py` | compares the placements of a known binder with the crystal complex |
| `phase4_probe_true_site.py` | scores the *correct* placement, to tell a shortlisting failure from a scoring failure |
| `selftest_synthetic.py` | end-to-end test on made-up surfaces (no MaSIF output needed) |
| `convert_score_weights.py` | one-off: converts MaSIF's pretrained scoring checkpoint into `score_nn_weights.npz`. Needs TensorFlow once |
| `score_nn_weights.npz` | the converted pretrained scoring network |
| `PHASE4_RESULTS_1YCR.md` | **the real run and the positive control: numbers and diagnosis** |

## How to run it

**Call the venv interpreter by its full path.** Bare `python` is either absent from the PATH or
resolves to a system Python 3.10 without numpy, scipy or open3d, so it fails either way.

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" phase4_prepare_inputs.py --export-dir ..\phase2_3_export
```

(or run `& "C:\Users\visha\.venvs\phase4\Scripts\Activate.ps1"` once, after which plain `python`
works in that window.)

That prints the `phase4_align_rescore.py` command to run next. **The printed command needs two
edits before it will run in PowerShell**: it starts with bare `python`, and it is split over lines
with a trailing `\`, which PowerShell does not understand as a continuation. Join it to one line and
use the interpreter path — the ready-made version is in `..\GUIDE.md`. Full commands and results are
in `PHASE4_RESULTS_1YCR.md`.

Environment: Python 3.13.9 with numpy 2.3.5, scipy 1.18.1 and open3d 0.20.0 — a virtual environment
is at `C:\Users\visha\.venvs\phase4`, and the package list is `..\requirements-phase4.txt`.
No TensorFlow, no Docker at run time.

## What was actually run

1. **Weight conversion** (earlier, in a Linux container). MaSIF's checkpoint
   (`transformation_training_data/models/nn_score/trained_model.hdf5.*`) -> `score_nn_weights.npz`.
2. **Numpy scorer verified against Keras.** Same weights in a rebuilt Keras model;
   **maximum absolute difference 5.7e-8** on random inputs. The numpy network reproduces the original.
3. **Synthetic end-to-end test passes** (re-run after this rewrite, unchanged result): the true
   complementary binder ranks first, the hidden rigid motion is recovered to **0.67 A**, decoys
   score at most 0.021.
4. **The real Phase 2/3 export, 1YCR** (2026-11-28, this Windows machine): 1,000 placements of
   9 binders on the predicted p53 peptide. MDM2, the known binder, ranks 3rd of 9 by best score
   (its best placement is rank 5 of 1,000). **No placement reproduces the crystal binding mode**
   (closest 14.2 A interface RMSD; MaSIF's own threshold is 5 A). Diagnosed, not guessed, in
   `PHASE4_RESULTS_1YCR.md`: the binder library's full-length AlphaFold models have disordered
   regions sitting in the real binding cleft (MDM2 residues 197-205 clash with the correctly
   placed peptide), so the true interface is not on the surface Phase 4 is given.

## What is still NOT established

- **No claim about ranking real binders.** The one known complex was not recovered, for the
  reason above. The control has to be repeated after the scaffolds are trimmed.
- **The rebuilt patch index lists have not been compared with MaSIF's own.** That needs the
  `pablogainza/masif` Docker image, which is not installed on this machine (nor in the WSL
  Ubuntu), so MaSIF cannot be re-run here at all. The lists are recomputed from the meshes with
  MaSIF's algorithm, with internal checks, but not cross-checked against the original output.
- **No comparison against `second_stage_alignment_nn.py` on the repo's own benchmark** (needs the
  Zenodo surfaces and descriptors).
- The scorer was trained on protein-protein interfaces; its behaviour on short peptides and on
  phosphorylated residues is untested.

## Kept identical to MaSIF

- **Alignment patches: 9 A radius, at most 100 points.** This is `masif_opts["site"]`, and it is
  what the original second stage reads for *both* the target and the binders
  (`subsample_patch_coords(..., precomp_dir_9A)` in `second_stage_alignment_nn.py`, same in
  `pdl1_benchmark_nn.py`). The 12 A / 200-point patches feed the descriptor network only.
  *An earlier version of this file and of the handover note said 12 A. That was wrong.*
- Patch construction: vertices from the patch index list, points pushed **0.25 A** outward along
  their normals, **target normals flipped** so the two surfaces face each other.
- Stage-1 shortlisting by Euclidean distance between the inverted target descriptor at a centre
  and the binders' straight descriptors, best **K** kept **per target centre**.
- RANSAC: radius **1.0 A**, **3**-point correspondences, checkers edge-length **0.9**,
  distance **1.5**, normal **pi/2**, **2000** iterations by default.
- ICP: point-to-plane, max distance **1.0 A**, started from the RANSAC transform.
- Scoring features: `1/distance-to-nearest-target-point` (floored at 0.5), `1/descriptor-distance`,
  `dot product of normals`; capped at **200** points; the same pretrained network.

## Changed, and why

1. **One target, no ground truth.** The original loops over a benchmark list and needs the known
   partner chain. This version takes one target and a binder manifest.
2. **Target patch centre.** The original picks it from `p1_sc_labels.npy` (shape complementarity),
   which exists only for a bound pair of chains; the single-target benchmark uses the highest mean
   MaSIF-site interface score. A lone predicted peptide has neither — the export's
   `p1_iface_labels.npy` are all zeros. So the centres are, in order of preference:
   given explicitly (`--center-vertices`), **Phase 3's own best descriptor pairs**
   (`phase4_prepare_inputs.py --centers shortlist`, the default), vertices near named residues
   (`--centers near-residues --residues A:19 A:23`, use this when the site is known, e.g. a
   phospho-site), or farthest-point sampling. **This is still the biggest judgement call in the
   stage.**
3. **Patch index lists rebuilt from the meshes.** The export leaves `p1_list_indices.npy` out and
   MaSIF cannot be re-run here. `masif_surface.py` recomputes them with MaSIF's algorithm
   (Dijkstra over mesh edges, sort by geodesic distance, keep the closest 100 within 9 A).
4. **No random pre-rotation.** The original randomly rotates each binder first, purely to prove
   RANSAC recovers the pose. Dropped.
5. **Open3D 0.10+ support.** Modern Open3D moved registration to `o3d.pipelines.registration`;
   its RANSAC takes `mutual_filter` and a confidence instead of `max_validation=500`.
   **Assumption: confidence 0.999** (`--confidence`). This is the one numerical difference from
   the original that could shift results.
6. **TensorFlow not needed at run time** (see the verification above).
7. **Own `.ply` reader** instead of `o3d.io.read_point_cloud`: the MaSIF `.ply` carries extra
   per-vertex properties between the coordinates and the normals, and the vertex order must stay
   exactly as written because the descriptor rows and patch lists index it. The reader also
   returns the faces, which the patch rebuild needs.
8. **A small guard on descriptor distance** — floored at 1e-6, where the original computes `1/d`
   with no floor (an exact match would give infinity).
9. **Contacts and clashes per pose** (`--target-pdb`): heavy-atom pairs within 4.5 A and under
   2.0 A. Reported, never used for ranking. A pose with no contacts, or with the rest of the
   binder driven into the peptide, is not a usable Phase 5 starting point.
10. **Outputs.** `phase4_ranked.csv`, `phase4_transforms.json` (4x4 matrices) and
    `poses/rankNNN_<binder>.pdb` (binder PDBs moved into the target frame).
    `--top` controls how many are recorded, `--write-poses` how many are written as PDBs.

    For Phase 5 these poses are used two ways: the contact residues define the site Phase 4
    predicts, and the pose itself is what the CB-Dock2 result is compared against. See
    `../Phase5_docking_plan.md`.

## Before trusting any number

- **The 1YCR control has to pass first.** It does not today. `PHASE4_RESULTS_1YCR.md` lists what
  to change in Phases 1-3 (trim the scaffolds; prepare 1YCR as a chain pair; export the full
  precomputation).
- RANSAC is random. `--seed` is fixed by default; repeat with other seeds to see stability.
- The CNN score is a complementarity ranking, not a binding energy. That is Phase 5's job.
