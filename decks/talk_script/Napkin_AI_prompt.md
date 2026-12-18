# Napkin AI prompt: AI-Driven Capture Ligand Discovery

Copy everything below the line into Napkin AI. If it is too long for one paste, paste one Part at a time (A, B, C, D), keeping the style block at the top of each.

---

Create a 22-slide scientific presentation, one visual per slide, from the text below.

Style:
- Audience: professor and classmates in a computational biology / bioinformatics course
- Clean, academic, minimal; white background; one accent colour (deep blue) plus one highlight colour (orange) for "my part" (Phases 4 and 5) and for phosphate groups
- Use flow diagrams, funnels, step sequences, comparison tables and labelled schematics; no decorative clip art, no stock people
- Keep every number exactly as written (Å values, scores, counts); do not invent data, charts or results
- Where a slide says "illustrative" or "schematic", label it that way on the visual
- Keep slide text short; use the bullets as labels inside the visual where possible
- Use the same funnel graphic on slide 2 and slide 22



### Part A: Background (3 slides)

**Slide 1. AI-Driven Capture Ligand Discovery**
- Goal: find a molecule that captures one specific peptidoform for an ELISA test
- Problem: blood holds thousands of near-identical peptide forms; e.g. tau with and without one phosphate (RLSYSTP vs RLSY(pS)TP)
- An antibody against "tau" catches every form; we need one that sees the phosphate
- Lab screening of thousands of candidates is slow and costly, so we narrow the list on the computer first
- My part: Phase 4 (alignment and rescoring) and Phase 5 (docking with CB-Dock2)
Visual: Left: two peptide strings, identical except for one highlighted phospho-serine. Right: a capture molecule bound to the phosphorylated one only. Title "AI-Driven Capture Ligand Discovery" and presenter name "Aparna" at the top.

**Slide 2. The pipeline: a five-phase funnel**
- Core idea: molecules bind through complementary surfaces (bump meets dip, positive meets negative, water-hating meets water-hating)
- Phase 1, Structure: predict the target's 3D shape (ESMFold)
- Phase 2, Surface: map shape and chemistry on the surface (MaSIF)
- Phase 3, Search: compare surface fingerprints, shortlist about 1,000 to 2,000 matches (MaSIF-search)
- Phase 4, Align and rescore: fit each candidate in 3D and score it, keep top 10 to 50 (my part)
- Phase 5, Dock: CB-Dock2 docks the final few and estimates binding strength (my part)
Visual: A funnel with five layers. Each layer: phase number, name, tool, and number of candidates left. Shade Phases 4 and 5 in a different colour to mark "my part".

**Slide 3. Phases 1 to 3 in brief (team's work)**
- Phase 1: ESMFold predicts the peptide's 3D structure from its sequence, output a PDB file; benchmark peptides from 1YCR and 1YWT
- Phase 2: add hydrogens, build a surface mesh, and record 5 features per surface point (2 shape, hydrophobicity, charge, hydrogen bonding); cut 12 Å patches around every point
- Phase 3: a pretrained network turns each patch into a fingerprint (a vector of numbers); the target is "flipped" so its fingerprint describes its ideal partner
- Search: smallest fingerprint distance between target and binder patches, keep the best 1,000 to 2,000
- Fingerprints say surfaces look complementary, but not that they fit together in 3D, which is what Phase 4 checks
Visual: Three small panels in a row: sequence to 3D peptide; peptide surface coloured by charge with one patch circled; two patches turning into vectors with a distance arrow and a short ranked list.


### Part B: Phase 4, alignment and rescoring (my part)

**Slide 4. Phase 4: purpose, inputs and outputs**
- Purpose: decide in 3D whether each shortlisted binder can really sit against the target, and score how good that placement is
- Inputs from Phases 2 and 3: target surface (.ply), flipped target fingerprints, binder surfaces, straight binder fingerprints, patch index files, binder PDBs
- Process: choose patch, build patches, RANSAC, ICP, CNN score, rank
- Outputs: ranked top 10 to 50, a 4x4 transformation per binder, binder PDBs moved into the target's frame
- Code: phase4_align_rescore.py, adapted from MaSIF's second-stage alignment
Visual: A box labelled "Phase 4" with input arrows on the left (file icons labelled surface, fingerprints, patches, PDBs) and output arrows on the right (ranked table, 4x4 matrix, moved PDB).

**Slide 5. Step 4a: choosing where on the target to bind**
- Every alignment starts from one centre point (vertex) on the target surface
- Original MaSIF picks it from shape-complementarity labels of the known partner
- For a lone peptide there is no known partner, so those labels do not exist
- My version: the user gives the centre (--center-vertices), or several centres are sampled across the surface (--auto-centers)
- For a phosphopeptide, the region around the phosphate is the natural choice
Visual: The peptide surface with the phosphorylated residue highlighted and a circle drawn around it labelled "chosen patch centre". A second small image with several evenly spaced dots labelled "auto-centres".

**Slide 6. Step 4b: building the two patches**
- Patch points come from the patch index files (12 Å around the centre)
- A normal is the arrow pointing straight out of the surface at each point
- Points are pushed 0.25 Å outward along their normals
- Target normals are flipped so that surfaces facing each other register as aligned
- Result: two point clouds with normals and fingerprints, ready to align
Visual: Two curved surfaces facing each other, with small arrows (normals) on each. Show target arrows reversed after flipping.

**Slide 7. Step 4c: RANSAC, rough placement**
- Goal: find the rigid motion (rotation plus shift, 6 numbers) that places the binder patch on the target patch
- Repeat about 2,000 times: pick 3 binder points, find target points with similar fingerprints, compute the motion that joins them
- Count how many points land within 1.0 Å of the target; keep the motion with the most
- Quick checks reject bad guesses: triangle edge lengths agree within 10%, matched points within 1.5 Å, normals roughly opposite
- Works even when most fingerprint matches are wrong
Visual: A three-panel sketch: three points picked on the binder, matched to three points on the target, then the whole binder patch moved into place. Show a rejected triangle with mismatched side lengths crossed out.

**Slide 8. Step 4d: ICP, fine placement**
- ICP = Iterative Closest Point; starts from the RANSAC placement
- Repeat until stable: match each binder point to the nearest target point, compute a small correction, apply it
- Point-to-plane version: minimises distance to the target surface, not to single points
- Maximum match distance 1.0 Å
- RANSAC finds the right region; ICP polishes the fit within it
Visual: Before and after picture: binder patch slightly misaligned over the target, then snugly fitted. Optional line graph of distance dropping over iterations (illustrative only, label it as a schematic).

**Slide 9. Step 4e: scoring the placement, the three features**
- A second, small pretrained network judges each placement
- For up to 200 points of the placed binder patch, it reads three numbers:
- 1 / distance to the nearest target point: how tightly the surfaces touch (large is good)
- 1 / fingerprint distance to that point: how chemically compatible the touching surfaces are (large is good)
- Dot product of the two normals: whether the surfaces face each other (near -1 is good)
- Output: a score from 0 to 1, the probability that this is a true binding placement
Visual: A close-up of two touching surfaces with one contact point highlighted and three labelled arrows: distance, fingerprint match, and normals facing.

**Slide 10. Step 4e: inside the scoring network**
- Six 1D convolution layers (8, 16, 32, 64, 128, 256 filters), each looking at one point at a time
- Global average pooling combines all points into one summary
- Dense layers (128 to 2) and softmax give the final probability
- Point order and number of points do not change the result
- Re-implemented in numpy so Phase 4 runs without TensorFlow
Visual: A left-to-right block diagram: 200 x 3 input, six stacked conv blocks with growing width, an averaging block, a narrowing stack of dense layers, and a single output "score 0 to 1".

**Slide 11. Step 4f: ranking, outputs, and what I changed from MaSIF**
- Sort by score, keep the top 10 to 50
- Outputs: phase4_ranked.csv (rank, binder, score, fit quality), phase4_transforms.json (4x4 matrices), moved binder PDBs for Phase 5
- Changes from MaSIF: one target vs a binder list; user-chosen patch centre; no random pre-rotation; modern open3d; numpy scorer; small floor on fingerprint distance
- Kept identical: patch building, RANSAC and ICP settings, the three features, the pretrained scorer
Visual: A two-column table: "Kept from MaSIF" and "Changed, and why". Under it, a sample of the ranked CSV with three illustrative rows (label as example layout, not real results).

**Slide 12. Phase 4 verification: the scorer matches the original**
- Converted MaSIF's pretrained scoring network into numpy weights
- Rebuilt the original Keras model and loaded the same weights
- Compared both on 5 random inputs of 200 x 3
- Maximum absolute difference: 5.7 x 10^-8
- Conclusion: the numpy scorer reproduces the original network
Visual: Two boxes, "Original Keras" and "My numpy version", both fed the same input, with an equals sign and the number 5.7e-8 between them.

**Slide 13. Phase 4 verification: synthetic test with a known answer**
- Built a bumpy target surface, a true complementary binder moved by a hidden random motion, and 3 random decoys
- True binder ranked 1st, score 1.000
- Hidden motion recovered to 0.67 Å surface RMSD
- Decoys: maximum score 0.021, median 0.0002
- This tests the code, not the biology
Visual: Bar chart: true binder 1.000 versus decoy maximum 0.021 and median 0.0002 (a log scale makes the decoys visible). Beside it, a small overlay of the recovered and true positions with "0.67 Å" labelled.

**Slide 14. How to read the Phase 4 score**
- The score ranks surface complementarity, from 0 to 1
- It is not a binding energy and not a measured affinity
- It is not a probability that the binder works in an ELISA
- RANSAC is random: fixed seed by default; repeat with different seeds to check stability
- Binding strength is estimated in Phase 5
Visual: A simple "Score means / Score does not mean" two-column layout.


### Part C: Phase 5, docking with CB-Dock2 (my part, planned)

**Slide 15. Phase 5: why docking is needed**
- Phase 4 reasons only about surfaces
- It ignores flexibility (side chains and loops move), water pushed out of the interface, and entropy (binding freezes motion)
- Docking uses an energy function that accounts for these
- Phase 4 still comes first: it cuts the list to 10 to 50, which is all a web server can handle
- Status: Phase 5 is planned, not yet run
Visual: A split panel: left, a surface-only view labelled "shape and chemistry"; right, the same interface with water molecules, moving side chains and an energy arrow, labelled "docking adds physics".

**Slide 16. The tool: CB-Dock2**
- CB-Dock2: a free web server for protein-ligand blind docking (cadd.labshare.cn/cb-dock2)
- CurPocket finds concave cavities on the receptor surface and ranks them
- AutoDock Vina docks the flexible ligand into the top 5 cavities; the receptor is held rigid
- FitDock also fits the ligand using a similar known complex when one exists
- Reported accuracy: top pose within 2 Å for about 85% of test cases; about a minute per job
Visual: A four-step flow: protein surface with cavities highlighted, top 5 cavities ranked, a box drawn on each with Vina docking inside, then a results table.

**Slide 17. How we use CB-Dock2 in the pipeline**
- Roles are reversed from Phases 1 to 4: the binder protein is the receptor, the target peptide is the ligand
- Reason: a 7 to 13 residue peptide has almost no cavity to dock into
- Prepare: clean both structures, add hydrogens at pH 7.4, keep the phosphate, convert the ligand with Open Babel
- From each Phase 4 pose, record the residues within 5 Å; this is the site Phase 4 predicts
- Submit, then compare: which cavity CB-Dock2 chose, and how far its pose is from the Phase 4 pose
Visual: Two columns: "Phase 4" with the peptide as the fixed target, and "Phase 5 / CB-Dock2" with the binder as receptor and the peptide as ligand. An arrow between them labelled "compare the predicted site".

**Slide 18. CB-Dock2: caveats and how results will be checked**
- Peptides are near AutoDock's torsion limit; long peptides may need trimming to their contact residues
- Vina has no explicit electrostatics term, so a phosphate-driven interaction may be under-scored
- The receptor is held rigid, so induced fit is not modelled
- Poor fit if both partners are small (macrocycles): a local Vina box from the Phase 4 pose suits better
- Checks: agreement with the Phase 4 site, the 1YCR and 1YWT benchmark, and negative controls
Visual: Two columns: "Caveats" and "Checks", four or five short lines each.


### Part D: Results so far, limitations, next steps

**Slide 19. Benchmark so far: 1YCR and 1YWT**
- 1YCR: p53 peptide with MDM2; 1YWT: phosphorylated Raf-1 peptide with 14-3-3
- Docked peptide backbone RMSD vs crystal: 2.673 Å (1YCR, 13 Cα), 2.305 Å (1YWT, 5 Cα)
- Both below the usual 3 Å threshold for a correct binding mode
- Produced with LightDock (earlier work); these two complexes will be rerun through CB-Dock2
- Open issue: all ten top poses gave identical RMSD; checking whether the pose files really differ
Visual: Overlay of docked and crystal peptide for 1YCR, with RMSD labelled. A small table with both complexes.

**Slide 20. Limitations**
- Predicted peptide shape may differ from the bound shape
- Phosphate charge may be lost during surface preparation; must be confirmed
- MaSIF networks were trained on protein-protein interfaces, not short peptides
- A short peptide may be smaller than one 12 Å patch
- Phase 4 has not yet run on real MaSIF output; CB-Dock2 not yet run on Phase 4 output
- CB-Dock2 is built for small drug-like ligands, so peptide docking is at the edge of its range
- Docking scores correlate only loosely with measured affinity
Visual: Two-column table: limitation, and the check or mitigation planned for it.

**Slide 21. Next steps**
- Positive control: run Phases 2 to 4 on 1YCR; MDM2 should rank top and its pose should match the crystal
- Confirm phosphate atoms and charge survive Phase 2 for SEP, TPO, PTR
- Save ESMFold confidence (pLDDT) and test an ensemble of peptide shapes
- Resolve the identical-pose question in the docking benchmark
- Confirm binder library type, then run the Phase 4 top hits through CB-Dock2 with negative controls
Visual: A timeline or checklist with five steps.

**Slide 22. Summary**
- Goal: a capture ligand for one specific peptidoform
- Phases 1 to 3 shortlist binders by surface fingerprints
- Phase 4 (built and code-verified): 3D fitting and neural scoring narrow the list to 10 to 50
- Phase 5 (planned): CB-Dock2 docks the best candidates and independently checks the Phase 4 site
- Final output: a few candidates with predicted bound structures, for synthesis and ELISA testing
Visual: The funnel from slide 2 again, with Phase 4 marked "built and tested" and Phase 5 marked "planned", ending in an ELISA plate icon.
