# CB-Dock2: requirements and procedure (Phase 5)

A one-page checklist. The reasoning behind it is in `Phase5_docking_plan.md`.
Server: https://cadd.labshare.cn/cb-dock2/ (free, no install, no licence, runs in a browser).

## 1. What you need

**Software**
| Tool | What for | Needed? |
|---|---|---|
| A web browser | running CB-Dock2 | yes |
| Open Babel | converting PDB to SDF/MOL2, adding hydrogens | yes |
| PyMOL or Biopython | cleaning files, listing contact residues, computing RMSD | yes |
| RDKit | 3D geometry and protonation for small-molecule binders | only for small molecules |
| AutoDock Vina (local) | fallback if the web server is too slow, or for small binders | optional |

**Files, per candidate**
| File | Where it comes from |
|---|---|
| Binder structure (PDB) | the binder PDB used in Phase 2 |
| Target peptide structure (PDB) | the Phase 1 ESMFold output, with SEP/TPO/PTR kept |
| Phase 4 pose of the binder | `phase4/out/poses/rankNNN_<binder>.pdb` |
| Phase 4 transform | `phase4_transforms.json` |
| Phase 4 score | the candidate's row in `phase4_ranked.csv` |

## 2. File formats CB-Dock2 accepts
- **Receptor:** PDB only.
- **Ligand:** SDF, MOL2, MOL or PDB, or a SMILES string, or a structure drawn in the browser.

## 3. Which molecule goes where
- **Protein binder** (MDM2, 14-3-3, affimer, engineered protein): receptor = the binder, ligand = the target peptide. A short peptide has no cavity, so it cannot be the receptor.
- **Small molecule or macrocycle binder:** receptor = neither is suitable. Use a local Vina run with a box from the Phase 4 pose instead.

## 4. Preparation steps
1. Remove water and unwanted hetero atoms from both files; keep the phosphate.
2. Add hydrogens at pH 7.4.
3. One chain per file, no alternate locations.
4. Convert the ligand: `obabel peptide.pdb -O peptide.sdf -h`
5. Open the converted file and confirm the phosphate atoms are still present.
6. If the peptide is long, trim it to the residues within about 5 Å of the binder in the Phase 4 pose, plus one residue each side.
7. Write down the Phase 4 contact residues on the binder. This is the site you will test CB-Dock2 against.

## 5. Running it
1. Open the server and choose blind docking.
2. Upload the receptor, then the ligand.
3. Submit with defaults (top 5 cavities).
4. Download the score table and the pose files.
5. Record per candidate: best Vina score (kcal/mol), which cavity, cavity size, contact residues.
6. Compare with Phase 4: overlap of contact residues, and RMSD between the CB-Dock2 pose and the Phase 4 pose.
7. Repeat for every candidate and for the negative controls.

## 6. Final table to produce
| binder | Phase 4 score | CB-Dock2 Vina score | cavity rank | contacts overlap Phase 4? | RMSD to Phase 4 pose |

## 7. Things to check before trusting the output
- Does the phosphate survive the conversion, with a sensible charge?
- Is the peptide inside CB-Dock2's torsion limit, or was it silently rejected or truncated?
- Did CB-Dock2 pick a cavity far larger than the ligand? Accuracy drops there.
- Do 1YCR and 1YWT come out right when run the same way?
