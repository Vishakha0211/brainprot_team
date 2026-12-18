# Slide plan v3: AI-driven capture ligand discovery

Updated 2026-10-31: Phase 5 now uses CB-Dock2 instead of LightDock, as the professor asked.

22 slides. Slides 1 to 3 cover everything before my part. Slides 4 to 22 cover Phase 4, Phase 5, results, limitations and next steps in full detail.
For each slide: **On slide** is the exact text to put on the slide. **Speaker notes** explain the concept. **Visual** says what to show.
Sources: PIPELINE_DEEP_DIVE.md, Study_Guide_Phases_1-5.md, Phase1-3_recap_and_handover.md, phase4/PHASE4_README.md, Phase5_docking_plan.md.

---

# Part A: Background (3 slides)

## Slide 1. AI-Driven Capture Ligand Discovery

**On slide**
- Goal: find a molecule that captures one specific peptidoform for an ELISA test
- Problem: blood holds thousands of near-identical peptide forms; e.g. tau with and without one phosphate (RLSYSTP vs RLSY(pS)TP)
- An antibody against "tau" catches every form; we need one that sees the phosphate
- Lab screening of thousands of candidates is slow and costly, so we narrow the list on the computer first
- My part: Phase 4 (alignment and rescoring) and Phase 5 (docking with CB-Dock2)

**Speaker notes**
A diagnostic ELISA plate works by having a capture molecule fixed to the plate that grabs only the molecule of interest. For tau, the disease signal can be a phosphate group on one particular residue, and every other form of tau has almost the same sequence. So the target is not a protein but a peptidoform: one short peptide in one modification state. The pipeline does not replace the lab. It turns "thousands of candidates" into "make these five first", and the ELISA experiment remains the real answer.

**Visual**
Left: two peptide strings, identical except for one highlighted phospho-serine. Right: a capture molecule bound to the phosphorylated one only. Title and your name at the top.

---

## Slide 2. The pipeline: a five-phase funnel

**On slide**
- Core idea: molecules bind through complementary surfaces (bump meets dip, positive meets negative, water-hating meets water-hating)
- Phase 1, Structure: predict the target's 3D shape (ESMFold)
- Phase 2, Surface: map shape and chemistry on the surface (MaSIF)
- Phase 3, Search: compare surface fingerprints, shortlist about 1,000 to 2,000 matches (MaSIF-search)
- Phase 4, Align and rescore: fit each candidate in 3D and score it, keep top 10 to 50 (my part)
- Phase 5, Dock: CB-Dock2 docks the final few and estimates binding strength (my part)

**Speaker notes**
Lock and key analogy: Phase 1 builds the lock, Phase 2 maps its bumps and charges, Phase 3 looks through a key catalogue for keys whose profile matches, Phase 4 physically tries each shortlisted key in the lock and scores the fit, and Phase 5 docks the best few with physics-based scoring to estimate how tightly the key holds. Each stage is slower but more precise than the one before, which is why the list shrinks at each step. MaSIF (Gainza et al., Nature Methods 2020) provides Phases 2 to 4; ESMFold and docking are added around it.

**Visual**
A funnel with five layers. Each layer: phase number, name, tool, and number of candidates left. Shade Phases 4 and 5 in a different colour to mark your part.

---

## Slide 3. Phases 1 to 3 in brief (team's work)

**On slide**
- Phase 1: ESMFold predicts the peptide's 3D structure from its sequence, output a PDB file; benchmark peptides from 1YCR and 1YWT
- Phase 2: add hydrogens, build a surface mesh, and record 5 features per surface point (2 shape, hydrophobicity, charge, hydrogen bonding); cut 12 Å patches around every point
- Phase 3: a pretrained network turns each patch into a fingerprint (a vector of numbers); the target is "flipped" so its fingerprint describes its ideal partner
- Search: smallest fingerprint distance between target and binder patches, keep the best 1,000 to 2,000
- Fingerprints say surfaces look complementary, but not that they fit together in 3D, which is what Phase 4 checks

**Speaker notes**
Phase 1: most peptidoforms have no experimental structure, so prediction is needed. Short peptides are often floppy, so one predicted shape may not match the bound shape. Phase 2: about 2 minutes per protein, the slowest step; a 12 Å patch is about the size of a typical contact. Phase 3: the "flip" negates the shape, charge and hydrogen-bond input features (not hydrophobicity) and mirrors the angle, before the network. The project document describes it as multiplying the output by -1; in the MaSIF code it is done on the inputs, and MaSIF writes both straight and flipped fingerprint files, so the flipped file is used as is. Search is only vector distances, so it is very fast.

**Visual**
Three small panels in a row: sequence to 3D peptide; peptide surface coloured by charge with one patch circled; two patches turning into vectors with a distance arrow and a short ranked list.

---

# Part B: Phase 4, alignment and rescoring (my part)

## Slide 4. Phase 4: purpose, inputs and outputs

**On slide**
- Purpose: decide in 3D whether each shortlisted binder can really sit against the target, and score how good that placement is
- Inputs from Phases 2 and 3: target surface (.ply), flipped target fingerprints, binder surfaces, straight binder fingerprints, patch index files, binder PDBs
- Process: choose patch, build patches, RANSAC, ICP, CNN score, rank
- Outputs: ranked top 10 to 50, a 4x4 transformation per binder, binder PDBs moved into the target's frame
- Code: phase4_align_rescore.py, adapted from MaSIF's second-stage alignment

**Speaker notes**
Phase 3 says "these patches look complementary". Phase 4 asks the stricter question: can the binder actually be placed against the target in 3D, with surfaces touching, facing each other and chemically compatible? The program takes one target and a list of binders in a CSV manifest (binder ID, surface, fingerprint, patch indices, PDB). It repeats the fingerprint shortlist itself, so it also works if only the fingerprints are delivered. Its outputs are what Phase 5 uses: the predicted binding site to check, and the structures to compare against.

**Visual**
A box labelled "Phase 4" with input arrows on the left (file icons labelled surface, fingerprints, patches, PDBs) and output arrows on the right (ranked table, 4x4 matrix, moved PDB).

---

## Slide 5. Step 4a: choosing where on the target to bind

**On slide**
- Every alignment starts from one centre point (vertex) on the target surface
- Original MaSIF picks it from shape-complementarity labels of the known partner
- For a lone peptide there is no known partner, so those labels do not exist
- My version: the user gives the centre (--center-vertices), or several centres are sampled across the surface (--auto-centers)
- For a phosphopeptide, the region around the phosphate is the natural choice

**Speaker notes**
In the MaSIF benchmark, the question is "can we rediscover a known complex?", so using the known partner to choose the patch is fair. For discovery that would be circular, because it uses the very partner we are trying to find. Also, single-chain preparation does not produce those label files at all. So the centre becomes an input. Auto-centres use farthest-point sampling, which spreads the centres evenly over the surface. This is the single most important human decision in Phase 4, because a binder can only be found for the patch we look at.

**Visual**
The peptide surface with the phosphorylated residue highlighted and a circle drawn around it labelled "chosen patch centre". A second small image with several evenly spaced dots labelled "auto-centres".

---

## Slide 6. Step 4b: building the two patches

**On slide**
- Patch points come from the patch index files (12 Å around the centre)
- A normal is the arrow pointing straight out of the surface at each point
- Points are pushed 0.25 Å outward along their normals
- Target normals are flipped so that surfaces facing each other register as aligned
- Result: two point clouds with normals and fingerprints, ready to align

**Speaker notes**
The 0.25 Å push is a small expansion kept from MaSIF. In a mesh representation, real contacting surfaces overlap slightly, and the expansion helps alignment. Flipping the target normals matters because two surfaces in contact point in opposite directions. After flipping, "facing each other" becomes "pointing the same way", which is what the alignment code expects. Each point carries its fingerprint, which is used in the next step to guess which points should meet.

**Visual**
Two curved surfaces facing each other, with small arrows (normals) on each. Show target arrows reversed after flipping.

---

## Slide 7. Step 4c: RANSAC, rough placement

**On slide**
- Goal: find the rigid motion (rotation plus shift, 6 numbers) that places the binder patch on the target patch
- Repeat about 2,000 times: pick 3 binder points, find target points with similar fingerprints, compute the motion that joins them
- Count how many points land within 1.0 Å of the target; keep the motion with the most
- Quick checks reject bad guesses: triangle edge lengths agree within 10%, matched points within 1.5 Å, normals roughly opposite
- Works even when most fingerprint matches are wrong

**Speaker notes**
RANSAC stands for random sample consensus. Most fingerprint matches between individual points are wrong. A normal best-fit using all of them would be pulled off by the wrong ones. RANSAC only needs one random draw where all 3 matches happen to be correct, and that draw will give the motion most points agree with. The edge-length check is the strongest filter: a rigid motion cannot stretch distances, so if the triangle on the binder and the triangle on the target have different side lengths, the match is wrong and is thrown out at once. Analogy: trying many ways of laying the key on the lock using only landmarks that look alike, and keeping the one where most of the key lines up.

**Visual**
A three-panel sketch: three points picked on the binder, matched to three points on the target, then the whole binder patch moved into place. Show a rejected triangle with mismatched side lengths crossed out.

---

## Slide 8. Step 4d: ICP, fine placement

**On slide**
- ICP = Iterative Closest Point; starts from the RANSAC placement
- Repeat until stable: match each binder point to the nearest target point, compute a small correction, apply it
- Point-to-plane version: minimises distance to the target surface, not to single points
- Maximum match distance 1.0 Å
- RANSAC finds the right region; ICP polishes the fit within it

**Speaker notes**
ICP only improves a placement that is already close. On its own it can get stuck in the wrong position, which is why RANSAC must go first. Point-to-plane means each binder point is pulled towards the local tangent plane of the target surface, which converges faster and is more accurate on smooth surfaces than pulling towards a single point. The RANSAC and ICP settings are the same as in the original MaSIF code.

**Visual**
Before and after picture: binder patch slightly misaligned over the target, then snugly fitted. Optional line graph of distance dropping over iterations (illustrative only, label it as a schematic).

---

## Slide 9. Step 4e: scoring the placement, the three features

**On slide**
- A second, small pretrained network judges each placement
- For up to 200 points of the placed binder patch, it reads three numbers:
- 1 / distance to the nearest target point: how tightly the surfaces touch (large is good)
- 1 / fingerprint distance to that point: how chemically compatible the touching surfaces are (large is good)
- Dot product of the two normals: whether the surfaces face each other (near -1 is good)
- Output: a score from 0 to 1, the probability that this is a true binding placement

**Speaker notes**
Alignment alone can place a binder somewhere that touches but is not a real binding mode. The scorer combines shape contact, chemical match and orientation for every contact point. Above 200 points, a random subset of 200 is used, as in MaSIF. The network was pretrained by the MaSIF authors on real protein-protein interfaces, so no training was needed.

**Visual**
A close-up of two touching surfaces with one contact point highlighted and three labelled arrows: distance, fingerprint match, and normals facing.

---

## Slide 10. Step 4e: inside the scoring network

**On slide**
- Six 1D convolution layers (8, 16, 32, 64, 128, 256 filters), each looking at one point at a time
- Global average pooling combines all points into one summary
- Dense layers (128 to 2) and softmax give the final probability
- Point order and number of points do not change the result
- Re-implemented in numpy so Phase 4 runs without TensorFlow

**Speaker notes**
A kernel size of 1 means each contact point is processed independently: the network learns what a single good contact point looks like. Averaging over all points then gives one overall judgement, and because averaging does not care about order or count, the network handles any unordered set of contacts. This is the same idea as PointNet. The original weights were converted once from MaSIF's checkpoint into score_nn_weights.npz, and the numpy version runs with only numpy, scipy and open3d.

**Visual**
A left-to-right block diagram: 200 x 3 input, six stacked conv blocks with growing width, an averaging block, a narrowing stack of dense layers, and a single output "score 0 to 1".

---

## Slide 11. Step 4f: ranking, outputs, and what I changed from MaSIF

**On slide**
- Sort by score, keep the top 10 to 50
- Outputs: phase4_ranked.csv (rank, binder, score, fit quality), phase4_transforms.json (4x4 matrices), moved binder PDBs for Phase 5
- Changes from MaSIF: one target vs a binder list; user-chosen patch centre; no random pre-rotation; modern open3d; numpy scorer; small floor on fingerprint distance
- Kept identical: patch building, RANSAC and ICP settings, the three features, the pretrained scorer

**Speaker notes**
The original script was a benchmark loop: for each known complex it randomly rotated the partner to prove RANSAC could recover it, then measured accuracy against the known answer. In discovery there is no known answer, so that loop was replaced by "one target versus a shortlist". The random rotation was dropped because it is only a test device. Modern open3d changed the RANSAC interface and now needs a confidence value instead of the old validation count; the script assumes 0.999, and this is the one place results could differ slightly from published MaSIF numbers. The floor on fingerprint distance (1e-6) only prevents division by zero for identical fingerprints.

**Visual**
A two-column table: "Kept from MaSIF" and "Changed, and why". Under it, a sample of the ranked CSV with three illustrative rows (label as example layout, not real results).

---

## Slide 12. Phase 4 verification: the scorer matches the original

**On slide**
- Converted MaSIF's pretrained scoring network into numpy weights
- Rebuilt the original Keras model and loaded the same weights
- Compared both on 5 random inputs of 200 x 3
- Maximum absolute difference: 5.7 x 10^-8
- Conclusion: the numpy scorer reproduces the original network

**Speaker notes**
This shows that removing the TensorFlow dependency did not change the scores. A difference of 5.7e-8 is at the level of normal floating-point rounding. This was run in a Linux test environment.

**Visual**
Two boxes, "Original Keras" and "My numpy version", both fed the same input, with an equals sign and the number 5.7e-8 between them.

---

## Slide 13. Phase 4 verification: synthetic test with a known answer

**On slide**
- Built a bumpy target surface, a true complementary binder moved by a hidden random motion, and 3 random decoys
- True binder ranked 1st, score 1.000
- Hidden motion recovered to 0.67 Å surface RMSD
- Decoys: maximum score 0.021, median 0.0002
- This tests the code, not the biology

**Speaker notes**
Because no real MaSIF output exists yet, I made a test where the right answer is known. The program had to pick the true binder out of decoys and work out how it had been moved. It ranked the true binder first with a near-perfect score, undid the motion to within 0.67 Å, and gave decoys scores close to zero. This shows RANSAC, ICP and the scorer work together correctly. It does not show how well the method ranks real binders for real peptides; that needs the 1YCR control.

**Visual**
Bar chart: true binder 1.000 versus decoy maximum 0.021 and median 0.0002 (a log scale makes the decoys visible). Beside it, a small overlay of the recovered and true positions with "0.67 Å" labelled.

---

## Slide 14. How to read the Phase 4 score

**On slide**
- The score ranks surface complementarity, from 0 to 1
- It is not a binding energy and not a measured affinity
- It is not a probability that the binder works in an ELISA
- RANSAC is random: fixed seed by default; repeat with different seeds to check stability
- Binding strength is estimated in Phase 5

**Speaker notes**
This is the point most likely to be questioned. A high score means the surfaces fit well in shape, chemistry and orientation, according to a network trained on protein-protein interfaces. It says nothing about water, flexibility or entropy, which strongly affect real binding. That is why the top hits go to Phase 5.

**Visual**
A simple "Score means / Score does not mean" two-column layout.

---

# Part C: Phase 5, docking with CB-Dock2 (my part, planned)

## Slide 15. Phase 5: why docking is needed

**On slide**
- Phase 4 reasons only about surfaces
- It ignores flexibility (side chains and loops move), water pushed out of the interface, and entropy (binding freezes motion)
- Docking uses an energy function that accounts for these
- Phase 4 still comes first: it cuts the list to 10 to 50, which is all a web server can handle
- Status: Phase 5 is planned, not yet run

**Speaker notes**
Phase 4 tells us two things: which candidates look good, and where on the target each one binds. Docking adds the physics that surface matching leaves out. Phase 4 has to come first because docking is slow and, as the next slide shows, the chosen tool is a web server submitted one job at a time, so the shortlist must already be short.

**Visual**
A split panel: left, a surface-only view labelled "shape and chemistry"; right, the same interface with water molecules, moving side chains and an energy arrow, labelled "docking adds physics".

---

## Slide 16. The tool: CB-Dock2

**On slide**
- CB-Dock2: a free web server for protein-ligand blind docking (cadd.labshare.cn/cb-dock2)
- CurPocket finds concave cavities on the receptor surface and ranks them
- AutoDock Vina docks the flexible ligand into the top 5 cavities; the receptor is held rigid
- FitDock also fits the ligand using a similar known complex when one exists
- Reported accuracy: top pose within 2 Å for about 85% of test cases; about a minute per job

**Speaker notes**
"Blind" means we do not tell it where the binding site is; it finds candidate sites itself. Inputs are the receptor as a PDB file and the ligand as SDF, MOL2, MOL, PDB or a SMILES string. Outputs are a ranked table of Vina scores in kcal/mol, the cavity each pose used, the contact residues, and downloadable pose files. The original CB-Dock got the top pose within 2 Å for 69.4% of the Astex benchmark, against 38.8% for plain blind docking; CB-Dock2 reports about 85%.

**Visual**
A four-step flow: protein surface with cavities highlighted, top 5 cavities ranked, a box drawn on each with Vina docking inside, then a results table.

---

## Slide 17. How we use CB-Dock2 in the pipeline

**On slide**
- Roles are reversed from Phases 1 to 4: the binder protein is the receptor, the target peptide is the ligand
- Reason: a 7 to 13 residue peptide has almost no cavity to dock into
- Prepare: clean both structures, add hydrogens at pH 7.4, keep the phosphate, convert the ligand with Open Babel
- From each Phase 4 pose, record the residues within 5 Å; this is the site Phase 4 predicts
- Submit, then compare: which cavity CB-Dock2 chose, and how far its pose is from the Phase 4 pose

**Speaker notes**
This is the biggest change from my earlier plan. LightDock could be restrained to the Phase 4 site, so Phase 5 was going to refine the Phase 4 pose. CB-Dock2 cannot be restrained, so Phase 5 becomes an independent check instead: if a blind method lands in the same place Phase 4 predicted, that agreement is real evidence, because the two use completely different reasoning. The reversed roles match the biology of our benchmarks: the p53 peptide sits in a cleft on MDM2, and the phospho-peptide sits in a groove on 14-3-3.

**Visual**
Two columns: "Phase 4" with the peptide as the fixed target, and "Phase 5 / CB-Dock2" with the binder as receptor and the peptide as ligand. An arrow between them labelled "compare the predicted site".

---

## Slide 18. CB-Dock2: caveats and how results will be checked

**On slide**
- Peptides are near AutoDock's torsion limit; long peptides may need trimming to their contact residues
- Vina has no explicit electrostatics term, so a phosphate-driven interaction may be under-scored
- The receptor is held rigid, so induced fit is not modelled
- Poor fit if both partners are small (macrocycles): a local Vina box from the Phase 4 pose suits better
- Checks: agreement with the Phase 4 site, the 1YCR and 1YWT benchmark, and negative controls

**Speaker notes**
I want to be open that CB-Dock2 is built for small drug-like ligands, so our use is at the edge of its range. The phosphate point matters most: the phosphate is the feature we need the binder to recognise, and Vina's scoring handles charge only indirectly through hydrogen bonds. These are worth raising with the professor. The three checks each answer a different question: does the blind result agree with Phase 4; can the pipeline rediscover a known complex; and does it score bad binders worse, which is the only evidence of specificity.

**Visual**
Two columns: "Caveats" and "Checks", four or five short lines each.

---

# Part D: Results so far, limitations, next steps

## Slide 19. Benchmark so far: 1YCR and 1YWT

**On slide**
- 1YCR: p53 peptide with MDM2; 1YWT: phosphorylated Raf-1 peptide with 14-3-3
- Docked peptide backbone RMSD vs crystal: 2.673 Å (1YCR, 13 Cα), 2.305 Å (1YWT, 5 Cα)
- Both below the usual 3 Å threshold for a correct binding mode
- Produced with LightDock (earlier work); these two complexes will be rerun through CB-Dock2
- Open issue: all ten top poses gave identical RMSD; checking whether the pose files really differ

**Speaker notes**
These numbers come from the team's existing LightDock benchmark report. If the ten pose files are identical, the pose ranking carries no information and only the single pose counts as evidence. Raise this yourself. Check the files (compare coordinates or file hashes) before the talk and update this slide with the result.

**Visual**
Overlay of docked and crystal peptide for 1YCR, with RMSD labelled. A small table with both complexes.

---

## Slide 20. Limitations

**On slide**
- Predicted peptide shape may differ from the bound shape
- Phosphate charge may be lost during surface preparation; must be confirmed
- MaSIF networks were trained on protein-protein interfaces, not short peptides
- A short peptide may be smaller than one 12 Å patch
- Phase 4 has not yet run on real MaSIF output; CB-Dock2 not yet run on Phase 4 output
- CB-Dock2 is built for small drug-like ligands, so peptide docking is at the edge of its range
- Docking scores correlate only loosely with measured affinity

**Speaker notes**
The highest-priority unknown is the phosphate: the charge tools use lookup tables by residue name, and if SEP, TPO or PTR are missing, the phosphate could be dropped or given zero charge, which would remove the very signal we want. For short peptides, a 12 Å patch may cover almost the whole peptide, so patches look alike. The open3d confidence setting (0.999) is the one numerical difference from the original MaSIF code.

**Visual**
Two-column table: limitation, and the check or mitigation planned for it.

---

## Slide 21. Next steps

**On slide**
- Positive control: run Phases 2 to 4 on 1YCR; MDM2 should rank top and its pose should match the crystal
- Confirm phosphate atoms and charge survive Phase 2 for SEP, TPO, PTR
- Save ESMFold confidence (pLDDT) and test an ensemble of peptide shapes
- Resolve the identical-pose question in the docking benchmark
- Confirm binder library type, then run the Phase 4 top hits through CB-Dock2 with negative controls

**Speaker notes**
The first step is the most important: until Phase 4 ranks MDM2 at the top for the p53 peptide, it is unvalidated on real data. The others address the main limitations from the previous slide.

**Visual**
A timeline or checklist with five steps.

---

## Slide 22. Summary

**On slide**
- Goal: a capture ligand for one specific peptidoform
- Phases 1 to 3 shortlist binders by surface fingerprints
- Phase 4 (built and code-verified): 3D fitting and neural scoring narrow the list to 10 to 50
- Phase 5 (planned): CB-Dock2 docks the best candidates and independently checks the Phase 4 site
- Final output: a few candidates with predicted bound structures, for synthesis and ELISA testing

**Speaker notes**
Close by repeating that the pipeline decides which experiments to run first; the ELISA test on real samples is the real answer. Then invite questions.

**Visual**
The funnel from slide 2 again, with Phase 4 marked "built and tested" and Phase 5 marked "planned", ending in an ELISA plate icon.
