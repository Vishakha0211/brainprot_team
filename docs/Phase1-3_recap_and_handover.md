# Phases 1-3: what they actually are now, and what Phase 4 gets from them

Rewritten on 2026-11-28. The earlier version of this file was a *handover note*:
Phases 2 and 3 did not exist yet, so it listed what a friend would have to
deliver and what Phase 4 would assume in the meantime. Those assumptions are no
longer needed. Phases 1 to 3 are implemented and have been run, and this file
now describes the real thing. The old wording is kept only where it still holds.

## The real implementation: `Pipeline.py`

`Pipeline.py` (in this folder) is the whole of Phases 1 to 3 in one script. It is
the file that produced `phase2_3_export/` (originally delivered as
`phase4_export.zip`). `import os.py` is an earlier, Phase-1-only version of the
same code and is superseded; it also has a typo that stops it running at all
(`if _name_ == "_main_"` instead of `__name__`/`__main__`).

What `Pipeline.py` does, in its own step numbering:

| Step | Function | What it does | Needs |
|---|---|---|---|
| 1 | `analyze_pdb`, `get_entities`, `get_sequence_and_ptm` | reads the RCSB entry, splits peptide from binder, pulls the sequence and any modified residues | internet |
| 1 | `run_esmfold2` | folds the peptide sequence (with PTMs) with ESMFold2 | `ESM_API_KEY`, internet |
| 1 | `use_alphafold_binder`, `download_alphafold_library` | fetches the AlphaFold models of the binder library | internet |
| 2 | `validate_peptide_structure` | checks the predicted peptide, including that a phosphate is complete | - |
| 2 | `masif_protonate` | `reduce` with a hand-written SEP dictionary, then places any missing backbone N-H geometrically | Docker |
| 2 | `masif_build_surface` | MSMS + PyMesh mesh regularisation | Docker |
| 2 | `masif_compute_features` | hydrogen bonds, hydropathy, APBS electrostatics, with SEP patched into pdb2pqr | Docker |
| 2 | `masif_extract_patches` | `04-masif_precompute.py masif_ppi_search` (12 A patches) | Docker |
| 3 | `masif_compute_descriptors` | the pretrained MaSIF-search network, 80-number descriptors per vertex | Docker |
| 3 | `masif_invert_target` | uses MaSIF's own `p1_desc_flipped.npy` for the target | - |
| 3 | `masif_build_library`, `masif_search` | the same for every binder, then nearest-descriptor search | Docker |
| - | `export_for_phase4` | packs everything Phase 4 needs into a folder and a zip | - |

**Every MaSIF step runs inside the `pablogainza/masif:latest` Docker image.**
Docker is **not installed on this Windows machine** (neither in Windows nor in the
WSL Ubuntu), and no copy of the pipeline's own `data/masif` tree is on this
machine either. So Phases 1 to 3 cannot be re-run here. They were run elsewhere,
and `phase2_3_export/` is their output.

## What the export actually contains

See `phase2_3_export/README.md`, written by the pipeline itself. In short:
target `1YCR_A` (the ESMFold-predicted p53 peptide, 592 surface vertices), nine
AlphaFold binder scaffolds (2,395 to 19,327 vertices), surfaces, protonated chain
PDBs, 80-column descriptors, the Phase 3 shortlist, and `reference/1YCR_real.pdb`
(the crystal complex) for checking an alignment.

p300 and CBP are missing: their surfaces failed to build. MDM2, the known binder
of this target, is in the library and came 5th of 9 on Phase 3's descriptor
distance alone.

## The one gap, and how Phase 4 fills it

The export leaves out the big precomputation files on purpose, including
`p1_list_indices.npy`, which is the list of patch members per vertex. Phase 4
needs exactly that to cut the two patches it aligns.

Those lists are a pure function of the surface mesh, and the meshes are in the
export (the `.ply` files carry both vertices and faces), so Phase 4 recomputes
them with MaSIF's own algorithm instead of guessing:
`phase4/masif_surface.py`, used by `phase4/phase4_prepare_inputs.py`. There is
nothing approximate in it beyond using scipy's Dijkstra in place of networkx's.

Two things to know:

1. **The alignment patches are 9 A / 100 points, not 12 A / 200.** MaSIF computes
   patches twice. `second_stage_alignment_nn.py` — the script Phase 4 is adapted
   from — reads the *9 A* lists (`masif_opts["site"]`) for both the target and the
   binders, while the 12 A ones feed the descriptor network. The earlier Phase 4
   notes said 12 A; that was wrong and is fixed.
2. **The rebuilt lists have not been compared against MaSIF's own output**, because
   that would need the Docker image. If the pipeline is ever run again, exporting
   with `python Pipeline.py export full` ships the real `p1_list_indices.npy`, and
   the two can be compared directly (note it would then be the 12 A version; a 9 A
   set needs `04-masif_precompute.py masif_site` to have been run as well).

## What Phase 4 receives (and what it no longer has to assume)

| Needed | Where it is | Status |
|---|---|---|
| target surface | `data_preparation/01-benchmark_surfaces/1YCR_A.ply` | delivered |
| inverted target descriptors | `data_preparation/descriptors/1YCR_A/p1_desc_flipped.npy` | delivered, already flipped, do not negate |
| binder surfaces + straight descriptors | same folders, per binder ID | delivered |
| patch index lists | not in the export | rebuilt from the meshes |
| binder PDBs in the surface frame | `data_preparation/01-benchmark_pdbs/<ID>.pdb` | delivered |
| which target vertex to bind at | no interface labels exist for a lone peptide | taken from Phase 3's own best descriptor pairs |

## Corrections to what was said earlier in the thread

These were in the old version of this file and still hold:

1. `p1_sc_labels.npy` is only produced when two chains are prepared together. A
   lone predicted peptide has no partner, so it does not exist, and Phase 4 does
   not need it.
2. For single-chain runs every file is `p1_*`, for the binders too.
3. The docx says to multiply the descriptors by -1 except hydropathy. In the code
   the flip is applied to the input *features* before the network and also mirrors
   the patch angles, so the right move is to use `p1_desc_flipped.npy` as it is.

And one correction to the old note itself:

4. It said the patch lists come from the 12 A precomputation directory. MaSIF's
   second stage uses the 9 A ones. See above.
