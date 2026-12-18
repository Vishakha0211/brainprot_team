# Phase 4 on the real Phase 2/3 output: what happened on 1YCR

Run on 2026-11-28 on the Windows machine, on `../phase2_3_export/` (the unpacked
`phase4_export.zip`). This replaces the earlier statement in `PHASE4_README.md`
that no real MaSIF data had ever been seen.

Headline: **Phase 4 runs end to end on the real output, and the 1YCR positive
control fails.** The known binder MDM2 is ranked 3rd of the 9 binders, but none
of the 1,000 placements reproduces the crystal binding mode (closest is 14.2 A
interface RMSD; under 5 A is what MaSIF counts as found). The cause has been
traced, and it is in the Phase 2/3 *inputs*, not in the Phase 4 code: the binder
library was built from untrimmed full-length AlphaFold models, and in MDM2's
model the disordered region around residues 197-205 sits inside the p53-binding
cleft.

## How it was run

> **Before you paste any of this.** Two things differ from a working PowerShell command.
> (1) Bare `python` will not work here — it is either not on the PATH or is a system Python 3.10
> without numpy, scipy or open3d. Use
> `& "C:\Users\visha\.venvs\phase4\Scripts\python.exe"` in its place, or activate the venv first with
> `& "C:\Users\visha\.venvs\phase4\Scripts\Activate.ps1"`.
> (2) The `^` line continuations below are **cmd.exe** syntax. PowerShell uses a backtick, so in
> PowerShell put each command on a single line instead. Ready-to-run one-line versions are in
> `..\GUIDE.md`.
>
> The commands are recorded below as they were originally run, since this file is the record of that
> run and its numbers.

```
python phase4_prepare_inputs.py --export-dir ..\phase2_3_export

python phase4_align_rescore.py ^
  --target-ply     ..\phase2_3_export\data_preparation\01-benchmark_surfaces\1YCR_A.ply ^
  --target-desc    ..\phase2_3_export\data_preparation\descriptors\1YCR_A\p1_desc_flipped.npy ^
  --target-indices ..\phase2_3_export\phase4_inputs\patch_indices\1YCR_A_list_indices.npy ^
  --target-pdb     ..\phase2_3_export\data_preparation\01-benchmark_pdbs\1YCR_A.pdb ^
  --manifest       ..\phase2_3_export\phase4_inputs\binders.csv ^
  --centers-file   ..\phase2_3_export\phase4_inputs\target_centers.txt ^
  --score-weights  score_nn_weights.npz --K 100 --top 1000 --write-poses 10 ^
  --out ..\phase2_3_export\phase4_out_1YCR

python phase4_positive_control.py --out-dir ..\phase2_3_export\phase4_out_1YCR ^
                                 --export-dir ..\phase2_3_export
python phase4_probe_true_site.py --export-dir ..\phase2_3_export --n-probe 12
```

Environment: a Python 3.13 virtual environment at `C:\Users\visha\.venvs\phase4`
with numpy 2.3.5, scipy 1.18.1, open3d 0.20.0. Nothing else is needed at run
time; TensorFlow and Docker are not.

Inputs: target `1YCR_A`, 592 surface vertices, 80-column flipped descriptors.
Nine binders, 2,395 to 19,327 vertices. Alignment patches 9 A / at most 100
points, rebuilt from the meshes (see `masif_surface.py`). Ten target centres,
the best distinct target vertices of Phase 3's `shortlist_patches.csv`
(583, 48, 475, 412, 3, 347, 567, 85, 122, 318). 10 x K=100 = 1,000 placements,
about four minutes.

## What the ranking says

Best CNN score per binder (full table in `phase4_out_1YCR/phase4_ranked.csv`):

| binder | best score | note |
|---|---|---|
| MUL1 Q969V5 | 0.699 | |
| RPA70 P27694 | 0.601 | |
| **MDM2 Q00987** | **0.407** | the known binder; its best placement is rank 5 of 1,000 |
| S100A4 P26447 | 0.350 | |
| TFB1 P32776 | 0.233 | |
| MDM4 O15151 | 0.201 | MDM4 is a genuine p53 binder too, and scores low |
| HMGB1 P09429 | 0.112 | |
| S100B P04271 | 0.099 | |
| TAF9 Q16594 | 0.023 | |

Phase 3 alone had MDM2 5th of 9. Phase 4 moves it to 3rd. That is an improvement
but not a result: with 9 binders, 3rd of 9 is close to chance.

## What the positive control says

`phase4_positive_control.py` superposes the crystal p53 peptide on the predicted
peptide, moves the crystal MDM2 chain into Phase 4's frame, and compares every
MDM2 placement with it.

- predicted-vs-crystal peptide CA RMSD: **2.67 A** — the error floor; ESMFold's
  peptide is not the crystal one.
- MDM2's best-scoring placement (rank 5, score 0.407): **30.1 A** interface RMSD.
- closest of all 1,000 placements to the crystal mode: rank 251, **14.2 A**,
  score 0.015.
- MaSIF's own benchmark calls a mode found at RMSD < 5 A. Nothing comes close.

## Why: the diagnosis

`phase4_probe_true_site.py` asks what score the *correct* placement gets, which
separates "the right pose was never built" from "the scorer does not like the
right pose".

1. **Stage 1 (descriptors) is not the problem.** The closest descriptor distance
   between truly facing patches is 1.102, which ranks **9th of 1,016,720**
   (centre, binder vertex) pairs considered. All ten target centres lie in the
   true interface. The true patch pair really is shortlisted and really is
   aligned.
2. **The correct placement scores ~0.** Scoring the exact crystal-derived
   placement with the pretrained network gives **0.001 at best** over twelve true
   interface patches. Started from those same patches, RANSAC + ICP walks 15 to
   37 A away from the truth. So the geometry the network is shown at the true
   site does not look like an interface to it.
3. **The binder surface at the true site is wrong.** The MDM2 scaffold is the
   full-length AlphaFold model (491 residues); only 25-109 is the p53-binding
   domain. With the peptide placed as in the crystal, **67 MDM2 atom pairs come
   within 2 A of it, and the clashing residues are 197-205** — a disordered
   stretch of the model lying in the binding cleft. Of the 40 MDM2 residues that
   contribute surface at the true site, only 23 belong to 25-109. MSMS therefore
   never saw the open cleft, and the descriptors and normals there describe a
   surface that does not exist in the real protein.

The same caveat is already in the export's own README ("Scaffolds are full-length
AlphaFold models used without trimming"); this is what it costs.

## What would make the control meaningful

In order of expected effect, and all of them in Phases 1-3, which need Docker:

1. **Trim the scaffolds before building surfaces.** Keep the structured domain
   (for MDM2, residues ~25-109) or at least drop residues with pLDDT below ~70
   (the pLDDT is in the B-factor column of `source_pdbs/`). Then rebuild
   surfaces, patches and descriptors. Without this, no amount of Phase 4 work can
   recover the right answer, because the right answer is not on the surface.
2. **Prepare 1YCR as a pair as well** (`00-raw_pdbs/1YCR.pdb`, chains A and B),
   so that MaSIF produces `p1_sc_labels.npy` and `p1_iface_labels.npy` for the
   crystal complex. That gives the original benchmark's own target-centre rule
   and a second, cleaner control: crystal peptide against crystal MDM2.
3. **Export with `python Pipeline.py export full`** so the real
   `p1_list_indices.npy` ships, and run `04-masif_precompute.py masif_site` too
   so the 9 A lists exist. Then the rebuilt lists in `masif_surface.py` can be
   checked against MaSIF's own, which has not been possible here.
4. Only then is it worth tuning Phase 4 (more centres, larger K, several RANSAC
   seeds).

## Honest statement for a write-up or a viva

Phase 4 is implemented, it runs on the real Phase 2/3 output, and its scorer is a
verified re-implementation of MaSIF's pretrained network (5.7e-8 against Keras).
On the one complex where the answer is known, it does not recover the answer. The
reason has been localised: the binder library's surfaces are full-length
AlphaFold models whose disordered regions occupy the real binding site, so the
true interface is not present on the surface the method is given. The stage that
Phase 4 owns — shortlisting, alignment, rescoring — does reach and align the true
patch pair; it is the input surface that is wrong. Until the scaffolds are trimmed
and the control is repeated, no claim should be made about how well the pipeline
ranks real binders.
