# Learning path: understand this pipeline by running it

Eleven lessons, in the order the pipeline itself works. Each one tells you what to read, gives you
a command to actually run, says what to look at afterwards, and states what you should then
understand. Budget two to three hours for the whole thing.

**This guide does not repeat what the others say.** It sequences them and makes you do things.
The three it sends you to:

- `BEGINNERS_GUIDE.md` — the from-scratch explanation, including a glossary and a line-by-line walk
  through the code. Your main reading.
- `GUIDE.md` — the short reference: what each file is, what it reads and writes.
- `COMPARISON_vs_MaSIF.md` — how our implementation relates to the published method.

**Every command below has been run exactly as written**, from `pipeline_final\`, in PowerShell.
If one fails, the problem is your shell's location or the interpreter, not the command.

---

## Lesson 0 — Make the tools work (10 minutes)

**Read:** `BEGINNERS_GUIDE.md`, Part 6 ("Running it").

**Run** — from `pipeline_final\`:

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" -c "import numpy, scipy, open3d, matplotlib; print('all four packages load')"
```

**You should now understand:** that bare `python` will not work here — it is either missing from the
PATH or a system Python 3.10 with none of these packages — and that the full interpreter path is how
you avoid both problems. Everything below uses it. If you prefer typing `python`, run
`& "C:\Users\visha\.venvs\phase4\Scripts\Activate.ps1"` once per window first.

---

## Lesson 1 — The target: a peptide as 3D coordinates (15 minutes)

**Read:** `BEGINNERS_GUIDE.md` Part 0 (the glossary — do not skip it) and Part 2.4.

**Run:**

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" -c "seen=[]; [seen.append(l[17:20]+l[22:26].strip()) for l in open('phase2_3_export/phase1_predicted/1YCR_peptide_predicted.pdb') if l.startswith('ATOM') and l[12:16]==' CA ']; print(len(seen),'residues:',' '.join(seen))"
```

**Look at:** the 15 residues it prints — `SER1 GLN2 GLU3 THR4 PHE5 ...`. Then open that `.pdb` file
in Notepad and read a few lines. Each line is one atom: its name, its residue, and three numbers for
where it sits.

**You should now understand:** that Phase 1's entire output is a text file of atom positions,
predicted by ESMFold from the sequence alone. This is the "lock" everything else is built around.

**Worth noticing:** none of these 15 residues is a modified one. The pipeline has a lot of
hand-written machinery to keep a phosphate alive through protonation and electrostatics
(`BEGINNERS_GUIDE.md` 2.6 and 2.8), but **this particular benchmark target has no phosphate**. That
machinery is real and necessary for the actual goal; it just is not exercised by 1YCR.

---

## Lesson 2 — The surface: from atoms to a skin of triangles (15 minutes)

**Read:** `BEGINNERS_GUIDE.md` Part 2.7.

**Run:**

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" -c "import sys; sys.path.insert(0,'phase4'); import masif_surface as ms; s=ms.read_masif_ply('phase2_3_export/data_preparation/01-benchmark_surfaces/1YCR_A.ply'); print('vertices', s['vertices'].shape, 'triangles', s['faces'].shape)"
```

**Look at:** `vertices (592, 3) triangles (1180, 3)`. 592 points in space, joined into 1,180
triangles. Then look at `figures/fig5_target_surface_and_centres.png` — those grey dots *are* these
592 vertices.

**You should now understand:** that the method never looks at atoms again after this point. From here
on the peptide *is* 592 surface points. Proteins touch each other with their outsides, so the outside
is what gets modelled.

---

## Lesson 3 — Features: what each spot on the surface is like (15 minutes)

**Read:** `BEGINNERS_GUIDE.md` Part 0 (the "Features" entry) and Part 2.8.

**Run:**

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" -c "import sys; sys.path.insert(0,'phase4'); import masif_surface as ms; s=ms.read_masif_ply('phase2_3_export/data_preparation/01-benchmark_surfaces/1YCR_A.ply'); print('vertex 583: charge %.2f  hbond %.2f  hphob %.2f  iface %.0f' % (s['charge'][583], s['hbond'][583], s['hphob'][583], s['iface'][583])); print('iface is zero everywhere:', bool((s['iface']==0).all()))"
```

**Look at:** two things. First, vertex 583 has an electrical charge, a hydrogen-bonding value and an
oiliness value — a described *place*, not just a point. Second, and more important:
`iface is zero everywhere: True`.

**You should now understand:** `iface` is MaSIF's label for "this part of the surface is a known
binding site". It is **all zeros for us**, because our peptide was predicted on its own and has never
been observed stuck to anything. MaSIF's own inputs are pairs of molecules already bound together, so
it gets this for free. We do not. Remember this — it comes back in Lesson 7 and is the single biggest
assumption in the whole pipeline.

---

## Lesson 4 — Patches: the unit everything works in (20 minutes)

**Read:** `BEGINNERS_GUIDE.md` Part 3.1, especially the 9 Å surprise at the end.

**Run** (takes about a minute — it computes every patch twice):

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" -c "import sys,statistics as st; sys.path.insert(0,'phase4'); import masif_surface as ms; s=ms.read_masif_ply('phase2_3_export/data_preparation/01-benchmark_surfaces/1YCR_A.ply'); v,f=s['vertices'],s['faces']; a=ms.compute_patch_indices(v,f,9.0,100); b=ms.compute_patch_indices(v,f,12.0,200); print('9 A  patches: median %d points, max %d' % (st.median([len(x) for x in a]), max(len(x) for x in a))); print('12 A patches: median %d points, max %d' % (st.median([len(x) for x in b]), max(len(x) for x in b)))"
```

Then look at one real patch:

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" -c "import numpy as np; i=np.load('phase2_3_export/phase4_inputs/patch_indices/1YCR_A_list_indices.npy',allow_pickle=True); print('patch for vertex 583 has', len(i[583]), 'points; it starts with vertex', i[583][0])"
```

**Look at:** the 9 Å patches cap at 100 points and the 12 Å ones at 200 — those caps are MaSIF's,
not ours. And vertex 583's patch holds 73 points and begins with 583 itself: a patch is a vertex plus
its neighbours, nearest first.

**You should now understand:** two patch sizes exist for two different jobs. **12 Å feeds the
fingerprint network; 9 Å is what the 3D alignment uses.** The specification document says 12 Å for
alignment and is wrong — see `COMPARISON_vs_MaSIF.md` §6. Also: "neighbours" means *walking across
the surface*, not straight-line distance.

**What would break if this were wrong:** patch membership is computed by walking a graph of mesh
edges. Most edges belong to two triangles, so they appear twice, and the library used here *adds*
duplicates together while MaSIF's *overwrites* them. Left alone, every shared edge would measure
twice its true length, every patch would come out too small — and nothing would crash. You would just
get quietly wrong answers. `masif_surface.py` de-duplicates first and has a self-check for exactly
this. **This is also the one part of the pipeline never verified against MaSIF's real output**, because
that needs Docker.

---

## Lesson 5 — Fingerprints: a patch as 80 numbers (20 minutes)

**Read:** `BEGINNERS_GUIDE.md` Parts 2.10 and 2.11.

**Run:**

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" -c "import numpy as np; d=np.load('phase2_3_export/data_preparation/descriptors/1YCR_A/p1_desc_flipped.npy'); print('inverted target descriptors:', d.shape)"
```

Now the important one — is the "inversion" just multiplying by −1?

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" -c "import numpy as np; s=np.load('phase2_3_export/data_preparation/descriptors/1YCR_A/p1_desc_straight.npy'); f=np.load('phase2_3_export/data_preparation/descriptors/1YCR_A/p1_desc_flipped.npy'); print('max |flipped - (-straight)| = %.3f' % np.abs(f-(-s)).max()); print('so flipped is NOT simply the negative:', not np.allclose(f,-s))"
```

**Look at:** `(592, 80)` — one 80-number fingerprint per vertex. And then the answer to the second
question: **no**, the flipped descriptors are nowhere near the negative of the straight ones. The
largest disagreement is about 13.

**You should now understand:** we are not looking for a binder that *resembles* our peptide. We want
its **opposite** — bumps for dents, positive for negative — because that is what fits. But MaSIF
produces that by flipping the *input features* and mirroring the patch geometry *before* running the
network, not by negating the 80 outputs afterwards. `p1_desc_flipped.npy` is already the answer.

**What would break if this were wrong:** if you negated `p1_desc_flipped.npy` thinking it still
needed inverting, you would be searching for a binder shaped like the peptide instead of like the
hole it fits. Every number downstream would still appear, perfectly formatted and completely
meaningless. Nothing would error.

---

## Lesson 6 — Shortlisting: do Phase 3 by hand (20 minutes)

**Read:** `BEGINNERS_GUIDE.md` Part 2.12.

**First look at the answer** — open `phase2_3_export/shortlist.csv`. The top row reads
`TFB1P32776, 1.001197099685669, 9254, 583`: the best match overall was TFB1's vertex 9254 against our
target's vertex 583, at a distance of 1.0012.

**Now compute that number yourself:**

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" -c "import numpy as np; t=np.load('phase2_3_export/data_preparation/descriptors/1YCR_A/p1_desc_flipped.npy'); b=np.load('phase2_3_export/data_preparation/descriptors/TFB1P32776_A/p1_desc_straight.npy'); print('distance target[583] to TFB1[9254] = %.6f' % np.linalg.norm(t[583]-b[9254]))"
```

**Look at:** it prints `1.001200`, against the CSV's `1.001197`. The same number, to the precision
the file was stored in.

**You should now understand:** Phase 3 is *only this*, repeated across every patch of every binder —
one subtraction and one square root per pair. That is why it is fast enough to screen a huge library,
and it is the entire reason fingerprints are worth computing. Notice also that this comparison is
pure chemistry-and-shape matching: **nothing here checks that the binder physically fits.** That is
Phase 4's job, and Lesson 8 shows the two stages disagreeing.

---

## Lesson 7 — Choosing where to bind (15 minutes)

**Read:** `BEGINNERS_GUIDE.md` Part 3.2.

**Run** (about a minute):

```powershell
cd phase4
```

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" phase4_prepare_inputs.py --export-dir ..\phase2_3_export
```

**Look at:** the block near the end headed `TARGET PATCH CENTRES`, and this line in particular:

```
note: the target .ply carries iface = 0 everywhere, so MaSIF's own centre rule cannot be used
```

That is Lesson 3's zero coming back. Then look at `figures/fig5_target_surface_and_centres.png`: the
orange dots are the ten spots it chose.

**You should now understand:** MaSIF picks the binding spot from labels that exist only because its
inputs are already-bound pairs. We have no such labels, so the code falls back to the target vertices
of Phase 3's best-matching pairs. **These ten spots are a guess** — an informed one, but a guess, and
if the real site is not among them, nothing downstream can find it.

---

## Lesson 8 — Alignment and scoring: the actual 3D fit (30 minutes)

**Read:** `BEGINNERS_GUIDE.md` Parts 3.3 and 3.4. Pay attention to why the target's normals get
flipped and why points are pushed 0.25 Å outward.

**Run.** The full run is 1,000 placements and takes several minutes. For a first pass use reduced
settings so you see it work in about a minute:

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" phase4_align_rescore.py --target-ply ..\phase2_3_export\data_preparation\01-benchmark_surfaces\1YCR_A.ply --target-desc ..\phase2_3_export\data_preparation\descriptors\1YCR_A\p1_desc_flipped.npy --target-indices ..\phase2_3_export\phase4_inputs\patch_indices\1YCR_A_list_indices.npy --target-pdb ..\phase2_3_export\data_preparation\01-benchmark_pdbs\1YCR_A.pdb --manifest ..\phase2_3_export\phase4_inputs\binders.csv --centers-file ..\phase2_3_export\phase4_inputs\target_centers.txt --score-weights score_nn_weights.npz --K 5 --ransac-iter 200 --top 20 --write-poses 2 --out my_first_run
```

> **These numbers are not results.** `--K 5 --ransac-iter 200` searches a tiny fraction of what the
> real run does. Use it to watch the machinery work, then read the real numbers from
> `..\phase2_3_export\phase4_out_1YCR\`. The command for the full run is in `..\GUIDE.md`.

**Look at:** the `best score per binder` table it prints, and then `my_first_run\phase4_ranked.csv`.
Each row is one placement: which binder, which patch, the score, how many atoms ended up in contact,
how many are clashing. Open one of the written poses in `my_first_run\poses\` — it is an ordinary PDB
of the binder, moved into position.

**You should now understand:** Phase 4 takes each shortlisted patch pair, uses RANSAC to guess a
rigid movement 2,000 times and keep the best, polishes it with ICP, then scores the result with
MaSIF's pretrained network on three things — how close the surfaces are, how well their fingerprints
match, and whether they face each other. The output is a ranked list of physical placements, not just
scores.

**What would break if this were wrong:** the contacts and clashes columns are *reported but never
used for ranking*. A pose can score well and still be nonsense — no contacts at all, or the rest of
the binder driven straight through the peptide. Always check those two columns before trusting a row.

---

## Lesson 9 — Reading the output (20 minutes)

**Read:** `figures/README.md`.

**Run** (from `pipeline_final\`, so `cd ..` first):

```powershell
& "C:\Users\visha\.venvs\phase4\Scripts\python.exe" visualise_results.py
```

**Look at**, in this order:

1. `fig1_score_distribution.png` — all 1,000 placements. Scores collapse almost immediately; only a
   handful are meaningfully above zero.
2. `fig3_phase3_vs_phase4_ranking.png` — the shortlist gets reordered once candidates are actually
   fitted. MDM2 moves 5th → 3rd. Lesson 6 said the two stages measure different things; this is them
   disagreeing.
3. `fig2_best_score_per_binder.png` — MDM2, the one scaffold known to bind this peptide, comes 3rd of 9.

**You should now understand:** how to read a ranking out of the pipeline. And at this point you
should feel reasonably good about it — MDM2 is in the top three, the stages are doing distinct work,
the numbers are clean.

**Now do Lesson 10, before you show any of this to anybody.**

---

## Lesson 10 — The honest lesson: why that ranking is not a success (30 minutes)

**Read:** `phase4/PHASE4_RESULTS_1YCR.md`, then `BEGINNERS_GUIDE.md` Part 5.

**Look at `fig4_control_failure.png`.**

1YCR is a solved crystal structure. We know exactly where MDM2 grips the p53 peptide, so for this
one case the right answer is checkable. The figure plots all 143 MDM2 placements against how far each
one is from that answer. There is a shaded band on the left marking where a correct pose would sit —
and **it is empty**. The closest placement is **14.2 Å** out, against the 5 Å threshold MaSIF itself
uses, and that near-miss scored 0.015, essentially zero. The placement that scored *best* is 30 Å out.

**Hold fig2 and fig4 side by side.** This is the lesson:

| `fig2` says | `fig4` says |
|---|---|
| MDM2 ranks 3rd of 9 | MDM2's best pose is 30 Å from the real site |
| the scores separate cleanly | the pose that nearly got it right scored almost nothing |
| looks like a working ranking | the one ranking we can check is wrong |

**fig2 is not evidence.** MDM2 placed 3rd for reasons unconnected to how it really binds, and the
other eight scaffolds have no known affinity for this peptide at all — so their scores have nothing to
be checked against. A ranking you cannot check is not a result.

**Now look at `fig6_placement_vs_crystal.png` for the cause.** The aqua cloud is MDM2's binding
domain where it really sits, wrapped around the blue peptide. The orange cloud is that same domain
where Phase 4 put it, 31 Å away. The faint haze is the explanation: the library was built from the
**untrimmed, full-length 491-residue AlphaFold model**, of which only about 85 residues are the real
binding domain. The rest is disordered tail — and in MDM2's model, residues 197–205 of that tail sit
directly inside the cleft the peptide needs.

**The true interface was never on the surface Phase 4 searched.** No alignment algorithm could have
found it. The code is not broken; the inputs are wrong.

**You should now understand** what has and has not been established:

- **Established:** the pipeline runs end to end on real data; the scoring network reproduces MaSIF's
  to 5.7e-8; a synthetic test with a known answer is solved correctly; 3D fitting meaningfully
  reorders the fingerprint shortlist.
- **Not established:** that this pipeline ranks real binders correctly. The single case where the
  answer is known came out wrong.

**What would have to change for the control to pass**, in order — each step blocked by the one above:

1. **Install Docker** and the `pablogainza/masif` image. Phases 1–3 cannot run at all without it.
2. **Trim the binder scaffolds to their structured domains** and re-run Phases 2–3. This is the
   direct fix for the cause above.
3. **Export the full precomputation, including the 9 Å set**, and compare MaSIF's real
   `p1_list_indices.npy` against the rebuilt one from Lesson 4 — currently unverified.
4. **Prepare 1YCR as a chain pair**, so real interface labels exist and Lesson 7's guess disappears.
5. **Re-run the control and require it to pass** — under 5 Å.

Until step 5 passes, the correct description of this work is: *a faithful port of MaSIF-search, wired
into a discovery pipeline, not yet validated on a real complex.*

---

## Where to go next

- `COMPARISON_vs_MaSIF.md` — how this relates to the published method, with file and line references
  on both sides. Read it before claiming anything is novel, or anything is MaSIF's fault.
- `Phase1-3_recap_and_handover.md` — what the Phase 2/3 export contains and how it was produced.
- `Phase5_docking_plan.md` and `CB-Dock2_requirements.md` (in the parent `bio` folder) — Phase 5,
  which is planned but not built.
- `10 october.pdf` (parent folder) — the MaSIF paper itself, *Deciphering interaction fingerprints
  from molecular surfaces using geometric deep learning*. Everything in Lessons 2–8 is its method.
