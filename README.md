# bio — AI-driven capture-ligand discovery pipeline

Reorganised 13 December 2026. Nothing was deleted. Files were moved into phase folders and
every path-sensitive group was moved together, so the scripts still run.

## Where everything is now

| Folder | What is in it |
|---|---|
| `01_phase1_peptide_structure/` | Phase 1: predict the target peptide's 3D shape. `phase1_fetch_and_fold.py` (was the file named `import os.py`), `predicted_structures/` (was `structures/`), `team_step1_code/` (was `Code/`) |
| `02_phase2_3_surface_and_search/` | Phases 2-3: build the molecular surface, compute features, compute descriptors, shortlist binders. `Pipeline.py` plus its driver scripts, the build folders, all four exports, the trimmed scaffolds, and `logs/` |
| `03_phase4_align_and_rescore/` | Phase 4 (your part): place each shortlisted binder in 3D and score it. The scripts, the three results documents, `outputs/` (the four runs and two probes) and `logs/` |
| `04_phase5_docking/` | Phase 5: CB-Dock2 docking. The plan, the requirements note, the benchmark report, and `docking_inputs/` (was `docking/`) |
| `docs/` | The study guide, the deep dive, the Phase 1-3 handover, and the original Word and PDF documents |
| `decks/` | `talk_script/` (was `deck/`) and `napkin_figures/` (was `napkin-deck/`) |
| `reference/` | `masif-master/`, the upstream MaSIF repository the code was ported from |
| `archive/` | `pipeline_final_snapshot_26oct/` (an older frozen copy of the whole pipeline) and the two big export `.zip` files |

## Read these first

1. `03_phase4_align_and_rescore/PHASE4_RESULTS_trimmed_and_crystal.md` — the current results (3 Dec).
2. `03_phase4_align_and_rescore/PHASE4_README.md` — the method, what matches MaSIF and what was changed.
3. `docs/Study_Guide_Phases_1-5.md` — the plain-language guide (written 26 Oct, so its results section is out of date).

## Running things after the move

- Phase 2-3 drivers resolve their own paths, so run them from inside
  `02_phase2_3_surface_and_search/`. They need Docker Desktop running.
- Phase 4 scripts take every path as a command-line argument, so they run from anywhere. Run
  them from inside `03_phase4_align_and_rescore/` so that `score_nn_weights.npz` is found.
  Exports are now at `..\02_phase2_3_surface_and_search\phase2_3_export*`.
- Two files were edited for the new layout: `compare_patch_lists.py` (its import path) and the
  usage examples in `make_pose_viewer.py` and `make_pymol_session.py`. No other code changed.
- Python environment: `C:\Users\visha\.venvs\phase4` (numpy, scipy, open3d). Phase 4 needs
  neither TensorFlow nor Docker.

## Use the export folders, not the zips

The two `.zip` files in `archive/` were written before the 9 A precomputation files were added,
so they are incomplete, and they carry the old "scaffolds are full-length, used without trimming"
caveat, which is false for the December runs.
