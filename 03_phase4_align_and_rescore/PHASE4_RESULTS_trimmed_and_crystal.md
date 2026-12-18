# Phase 4 on 1YCR, rebuilt: trimmed scaffolds, and the crystal peptide

Run on 2026-12-03 on the Windows machine, with Docker and `pablogainza/masif:latest`
now working. This file **adds to** `phase4/PHASE4_RESULTS_1YCR.md`; it replaces
nothing, and neither `phase2_3_export/` nor `phase4_out_1YCR/` was touched.

Three runs, each a step closer to MaSIF's own benchmark conditions:

| # | Target peptide | Binder library | Target centres | Folder |
|---|---|---|---|---|
| A | ESMFold prediction (as before) | 9 **trimmed** scaffolds | 10, from Phase 3 | `phase4_out_1YCR_trimmed/` |
| B | **crystal** p53 (1YCR chain B) | the same 9 trimmed | 10, from Phase 3 | `phase4_out_1YCR_crystalpep/` |
| C | crystal p53, prepared as a **chain pair** | the same 9 trimmed | **1**, MaSIF's own rule | `phase4_out_1YCR_chainpair/` |

## The headline

| | before (untrimmed) | A: trimmed | B: + crystal peptide | C: + MaSIF's centre |
|---|---|---|---|---|
| MDM2 rank, Phase 3 | 5 of 9 | **1 of 9** (0.872) | 1 of 9 (0.944) | — |
| MDM2 rank, Phase 4 | 3 of 9 | 2 of 9 (0.858) | **1 of 9** (0.998) | **1 of 9** (0.998) |
| interface RMSD of its best-scoring pose | 30.1 Å | 20.6 Å | **0.90 Å** | **1.03 Å** |
| best interface RMSD in the top 10 | — | 11.6 Å | **0.72 Å** | **0.91 Å** |
| closest pose of all | 14.2 Å (rank 251) | 2.09 Å (rank 526) | 0.71 Å (rank 22) | 0.91 Å (rank 7) |
| MDM2 poses under 5 Å | 0 | 2 of 273 | 147 of 224 | 24 of 35 |
| CNN score of the *exact* crystal placement | 0.001 | 0.004 | **0.995** | — |
| peptide error floor | 2.67 Å | 2.67 Å | 0.00 Å | 0.00 Å |

**Trimming alone does not rescue the control. Replacing the predicted peptide with
the crystal one does, completely.** The scorer is not the problem: handed the true
placement against a crystal-accurate peptide it answers 0.995, and against the
predicted peptide it answers 0.004 for the same binder at the same site.

## Two warnings that must not be softened

1. **The control script's "found" verdict is misleading.** It prints *the true
   binding mode IS among the Phase 4 poses* whenever **any** of the 1,000 poses is
   under 5 Å, regardless of its rank. In run A that verdict rests on 2 poses of
   273, ranked 525th and 526th, scoring 0.032 while wrong poses score 0.858. Read
   the rank alongside the verdict, always.
2. **Run A moves with the random seed.** Three seeds:

   | seed | MDM2 rank | poses under 5 Å | best of those | best RMSD in top 100 |
   |---|---|---|---|---|
   | 0 | 2 of 9 | 2 | rank 526, 2.09 Å | 10.5 Å |
   | 1 | 4 of 9 | 1 | rank 848, 4.09 Å | 5.4 Å |
   | 2 | 2 of 9 | 3 | rank 188, 4.52 Å | 6.4 Å |

   No seed put a correct pose in the top 100. Runs B and C are stable by contrast
   (MDM2 rank 1 and a sub-1 Å top pose on all three seeds).

## What each run says

### A — trimmed scaffolds, predicted peptide

Trimming moved MDM2 from 5th to 1st in Phase 3 and produced the first pose that
reproduces the crystal mode at all (2.09 Å, against 14.2 Å before). So the
diagnosis in `PHASE4_RESULTS_1YCR.md` was right as far as it went: the buried
cleft really was blocking the true interface. But the ranking did not follow, and
MDM4 — a genuine p53 binder, so not a bad answer — outscores MDM2.

`phase4_probe_true_site_trimmed/`: the true patch pair is now rank **3 of
281,350**, so stage 1 is not the bottleneck. The exact crystal placement scores
**0.004** at best over 12 true interface patches, and RANSAC+ICP started from
those patches walks 5–24 Å away. The scorer rejects the right answer.

### B — the crystal peptide

Same library, same parameters, same centres rule; only the target surface changes.
MDM2 takes rank 1 at 0.998 with its best pose **0.90 Å** from the crystal mode,
and 147 of its 224 poses are under 5 Å. The exact crystal placement now scores
**0.995**, and the true patch pair is rank **1 of 281,350**.

**So the failure localises to Phase 1, not to Phase 4's scorer.** The ESMFold
peptide is 2.67 Å from the crystal conformation, and that is enough to make the
pretrained network reject the correct placement.

### C — 1YCR as a chain pair, MaSIF's own centre rule

MaSIF's stock scripts (`01-pdb_extract_and_triangulate.py`,
`04-masif_precompute.py masif_ppi_search|masif_site`,
`masif_ppi_search_comp_desc.py`) were run on the crystal complex as `1YCR_B_A`,
p1 = the peptide. This produces what no single-peptide run can:
`p1_sc_labels.npy` and **real** `p1_iface_labels.npy` (178 of 539 vertices are
interface, where the lone-peptide path writes zeros everywhere).

MaSIF's own rule — `argmax` of the median shape-complementarity label — picks
vertex **39**, and this run uses that single centre, as the original does, and
MaSIF's own `p1_list_indices.npy` rather than our rebuilt lists. 100 poses, not
1,000. MDM2 is rank 1 (0.998) with its best pose **1.03 Å** out; the closest is
rank 7 at 0.91 Å; 24 of its 35 poses are under 5 Å.

This is the cleanest statement that the port is faithful: given MaSIF's own
inputs, MaSIF's own centre and a crystal structure, the stage recovers the answer
in its top pose.

## The patch index lists finally check out

The open question in `PHASE4_README.md` ("the rebuilt patch index lists have not
been compared with MaSIF's own") is now closed. With `export full` the real
`p1_list_indices.npy` ships, so `compare_patch_lists.py` compares them directly.

**Every list is identical, including member order**, for all 28,727 vertices of
the 10 structures, at 9 Å/100 points and at 12 Å/200 points alike — 20 of 20
structure-radius combinations, mean Jaccard overlap 1.000000. The `p1_X/Y/Z`
coordinates match the `.ply` vertices exactly (max difference 0). Table:
`patch_list_comparison_trimmed.csv`.

`masif_surface.py` is therefore an exact reimplementation, and the de-duplication
subtlety in `mesh_edge_graph()` is confirmed correct.

## Honesty about what B and C do not prove

- **The answer is partly in the input.** B's target is the peptide conformation
  taken *from the complex it is scored against*, and C's centre comes from shape
  complementarity computed against the real MDM2 chain. This is exactly MaSIF's
  own benchmark setup, which is the point — it shows the port works where the
  original was validated. It says nothing about prospective use, where neither is
  available.
- **MDM2 is the only scaffold trimmed using knowledge of its binding site**
  (residues 25–109). The other eight were trimmed by pLDDT alone. Its improved
  rank is not a blind result.
- **Three scaffolds were cut badly by the pLDDT rule.** It keeps the longest
  confident run, which splits S100A4 in half at a four-residue dip (47–50) and
  discards other confident domains of RPA70 (eight runs) and TFB1 (ten). Treat
  those three ranks as unreliable, and a fresh cut surface may itself look
  artificially complementary.
- **HMGB1 produced no poses** in runs A and C, and p300 and CBP were not
  attempted.
- Nine binders remains a demonstration, not a library.

## What to do next

1. **The peptide conformation is now the bottleneck, so attack that.** Fold the
   p53 peptide as a complex with MDM2, or ensemble several predictions and score
   each, rather than relying on one lone-peptide prediction. The 2.67 Å gap is
   what the scorer cannot forgive.
2. **Trim by domain, not by pLDDT run**, for the other eight scaffolds, and
   re-check S100A4, RPA70 and TFB1.
3. Keep reporting rank *and* RMSD together, and keep repeating runs over seeds.

## How these runs were made

Every new artefact sits in its own folder; `Pipeline.py` was not edited. The
driver scripts import it and stub out `esm`, `biotite` and `dotenv`, which only
Phase 1 needs, and reuse the Phase 1 peptide rather than re-folding it.

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" trim_scaffolds.py --src phase2_3_export\source_pdbs --out source_pdbs_trimmed
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" run_trimmed_phase2_3.py build   # then: export
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" run_crystal_peptide.py build    # then: export
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" run_chainpair.py prep
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" build_chainpair_export.py
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" compare_patch_lists.py phase2_3_export_trimmed patch_list_comparison_trimmed.csv
```

Phase 4 itself was run exactly as the recorded run (`K=100`, `--top 1000`,
`--write-poses 10`), per export, followed by `phase4_positive_control.py` and
`phase4_probe_true_site.py`. Full commands are in `phase4_run_*.log`.

Both Phases 2–3 precomputations were run this time: `masif_ppi_search` (12 Å, the
descriptors) **and** `masif_site` (9 Å, which Phase 4's alignment actually reads
and which the old export lacked), and the export was taken with
`include_full_precomputation=True`.

Use the `phase2_3_export_*` **folders**, not the `.zip` files beside them: the
zips are made by `export_for_phase4` before the 9 Å files are added, so they lack
them, and they carry the old "scaffolds are full-length, used without trimming"
caveat, which is false for these runs. The folders' own `README.md` has been
corrected.
