# Phase 5 plan: docking with CB-Dock2

Revised 2026-10-31: the professor asked for **CB-Dock2** instead of LightDock. Not run yet.
Facts about CB-Dock/CB-Dock2 come from the two papers (Liu et al., Acta Pharmacol Sin 2020 for CB-Dock; Liu et al., Nucleic Acids Res 2022, doi:10.1093/nar/gkac394 for CB-Dock2) and a published review. I could not open the CB-Dock2 manual page itself, so items marked **(check)** should be confirmed on the server at https://cadd.labshare.cn/cb-dock2/.

## 1. What CB-Dock2 is and how it works

CB-Dock2 is a free **web server** for **protein-ligand blind docking**. "Blind" means you do not tell it where the binding site is; it finds candidate sites itself.

1. **Cavity detection (CurPocket).** It scans the protein surface for concave regions (pockets and grooves) and ranks them by size. By default it docks into the **top 5 cavities** (CB-Dock paper).
2. **Docking box.** For each cavity it centres a box on the cavity and sizes it from the cavity and the ligand, with a 10 Å margin.
3. **Structure-based docking.** It runs **AutoDock Vina** in each box. The protein is held rigid; the ligand is flexible.
4. **Template-based docking (FitDock).** New in CB-Dock2: if a similar protein-ligand complex exists in the BioLiP database, it also fits the ligand using that template.
5. **Output.** A ranked table of poses with Vina scores (kcal/mol), cavity size and box centre/size, contact residues, an interactive 3D view, and downloadable pose files.

**Inputs it accepts:** protein (receptor) as **PDB**; ligand as **SDF, MOL2, MOL or PDB**, or as a **SMILES** string or drawn structure.

**Reported accuracy:** CB-Dock placed the top pose within 2 Å of the crystal pose for 69.4% of the Astex benchmark (vs 38.8% for plain blind docking); CB-Dock2 reports about 85% within 2 Å. Average time was about 1 minute per job on a desktop CPU (CB-Dock paper).

## 2. How this changes our Phase 5

| | Previous plan (LightDock) | Now (CB-Dock2) |
|---|---|---|
| Where to dock | Local search, restrained to the Phase 4 contact site | Blind: the server picks the top 5 cavities itself |
| Engine | LightDock (protein-protein), OpenMM refinement | AutoDock Vina inside each cavity (+ FitDock templates) |
| What can be docked | Protein or peptide partners | Small-molecule-sized ligands into a protein |
| How it runs | Local, scriptable, batch | Web server, one job at a time through a browser |
| How Phase 4 is used | Phase 4 pose is the starting point | Phase 4 pose becomes an **independent cross-check**: does CB-Dock2's best cavity match where Phase 4 placed the binder? |
| Score | Docking energy + refinement | Vina score (kcal/mol), a relative ranking |

The main conceptual change: Phase 5 is no longer "polish the Phase 4 pose". It becomes "dock independently, then check agreement with Phase 4". Agreement between two different methods (surface fingerprints vs Vina physics-style scoring) is useful evidence in itself.

---

## 3. How well CB-Dock2 fits our problem

CB-Dock2 is designed for one protein receptor plus one small flexible ligand. Our pipeline has a short peptide target and binders that may be proteins, affimers or macrocycles. Three points follow.

### 3a. Which molecule should be the receptor

A 7 to 13 residue peptide has almost no pocket, so cavity detection on the peptide will give weak results.

- **Protein binders (MDM2, 14-3-3, affimers, engineered proteins):** use the **binder as the receptor** and the **target peptide as the ligand**. This matches the biology of 1YCR (p53 peptide sits in the MDM2 cleft) and 1YWT (phospho-peptide in the 14-3-3 groove). This is the recommended setup.
- **Small molecules or macrocycles as binders:** both partners are small, so neither makes a good receptor. CB-Dock2 is a weak fit here. A local AutoDock Vina run with a box taken from the Phase 4 pose is more suitable.
- **Two large proteins:** CB-Dock2 is a protein-ligand server, not a protein-protein docking server. Some listings mention protein-protein docking for this group's tools **(check on the server)**, but the published CB-Dock2 work is protein-ligand.

### 3b. Peptides as ligands sit at the edge of Vina's range

AutoDock Vina searches one dimension per rotatable bond. A peptide has many, from both backbone and side chains, and AutoDock preparation tools cap the number of active torsions (32 in standard AutoDock) **(check what CB-Dock2 allows)**. A longer peptide may be rejected or docked poorly.

The 1YWT phospho-peptide is short and should be fine. The 1YCR p53 peptide, about 13 residues, is near the limit. Two ways to stay inside it: trim the peptide to the residues that actually contact the binder, or fix the backbone so only side chains rotate.

### 3c. The phosphate

Vina's scoring function has no explicit electrostatics term; charged contacts enter mainly through its hydrogen-bond term. The phosphate is exactly the feature we need the binder to recognise, so Vina may not reward the correct phospho-specific pose as strongly as it should. Worth stating plainly in any write-up.

The phosphate also has to survive file conversion: check that SEP, TPO and PTR keep their phosphate atoms and a sensible protonation state (usually a charge of -2 at pH 7.4) in the ligand file.

### 3d. Practical limits

CB-Dock2 runs in a browser, one job per submission, with manual upload and download. That suits the Phase 4 top 10 to 50, not hundreds of candidates. Expect roughly a minute of compute per job plus queue time. There is no way to restrain docking to the Phase 4 site, so agreement with Phase 4 is something we measure afterwards rather than something we impose.

---

## 4. Requirements

### 4a. What you need before starting
- A browser and the CB-Dock2 server at https://cadd.labshare.cn/cb-dock2/. No install, no licence.
- Phase 4 output for each candidate: the moved binder PDB (`poses/rankNNN_<binder>.pdb`), the 4x4 transform in `phase4_transforms.json`, and the row in `phase4_ranked.csv`.
- The Phase 1 target peptide PDB, with its modified residues kept.
- Locally, for file preparation and checking: Open Babel (format conversion), PyMOL or Biopython (cleaning, contact residues, RMSD), and RDKit for small molecules.

### 4b. File formats
| Role | Format CB-Dock2 takes | How we produce it |
|---|---|---|
| Receptor (the binder protein) | PDB | from the binder PDB used in Phase 2, cleaned |
| Ligand (the target peptide) | SDF, MOL2, MOL or PDB | convert the Phase 1 peptide PDB with Open Babel |
| Ligand (small molecule binder) | SDF, MOL2, MOL, PDB or SMILES | RDKit 3D generation, then export |

### 4c. Preparing the files
1. Remove water and any unwanted hetero atoms from both files. Keep the phosphate.
2. Add hydrogens at pH 7.4.
3. Keep one chain per file, with no alternate locations and no gaps in the part that matters.
4. Convert the ligand: `obabel peptide.pdb -O peptide.sdf -h --partialcharge gasteiger`, then open the result and confirm the phosphate atoms are still there.
5. Trim the peptide if it is long: keep the residues within about 5 Å of the binder in the Phase 4 pose, plus one residue on each side.
6. Record, from the Phase 4 pose, the list of binder residues within 5 Å of the peptide. This is the site Phase 4 predicts, and is what you compare the CB-Dock2 result against.

### 4d. Procedure
1. Open CB-Dock2 and choose blind docking.
2. Upload the receptor (binder protein) and the ligand (target peptide or small molecule).
3. Submit with default settings, which dock into the top 5 cavities.
4. Download the results: the score table and the pose files.
5. For each candidate record: Vina score of the best pose (kcal/mol), which cavity it chose, cavity size, and the contact residues.
6. Compare with Phase 4: do the CB-Dock2 contact residues overlap the Phase 4 contact residues? Compute the RMSD between the CB-Dock2 pose and the Phase 4 pose.
7. Repeat for every candidate and for the negative controls.
8. Build the final table: binder, Phase 4 score, CB-Dock2 Vina score, chosen cavity, overlap with the Phase 4 site, RMSD to the Phase 4 pose.

### 4e. Optional local fallback
If the web server is too slow for the number of candidates, or if a binder is small, run AutoDock Vina locally with a box centred on the Phase 4 contact site, sized to cover the contacts plus about 8 Å. This gives the same Vina score without cavity detection, and can be scripted over all candidates.

## 5. Validation
- **Agreement:** does CB-Dock2 choose the cavity that Phase 4 pointed at, and how far is its pose from the Phase 4 pose? Two independent methods agreeing is real evidence.
- **Benchmark:** run 1YCR and 1YWT the same way. The p53 peptide should dock into the known MDM2 cleft, and the Raf-1 phospho-peptide into the 14-3-3 groove. Compare with the crystal structure.
- **Negative controls:** include binders that should not work and check they score worse.

## 6. What to say about the results
- The Vina score is a relative ranking, not a measured binding affinity.
- The receptor is held rigid, so induced fit is not modelled.
- Accuracy drops when the cavity is much larger than the ligand, and on unbound (apo) structures.
- Vina has no explicit electrostatics term, which matters for a phosphate-driven interaction.

## 7. Notes on the earlier LightDock work
The `docking/` folder holds the team's earlier LightDock runs for 1YCR and 1YWT, and `Benchmark_Report_Docked_Peptides_vs_RCSB_Native.md` reports backbone RMSD of 2.673 Å (1YCR) and 2.305 Å (1YWT). Keep those as prior work and say they were produced with LightDock. The report's ten poses all give identical RMSD and may be identical files; check this (compare coordinates or file hashes) before using the numbers. Re-running these two complexes through CB-Dock2 is the natural way to show the new route works.
