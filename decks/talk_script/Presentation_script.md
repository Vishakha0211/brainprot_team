# Presentation script: AI-Driven Capture Ligand Discovery

What to say for each of the 22 slides, in first person. About 20 to 23 minutes at a normal speaking pace (around 3,000 spoken words). To get under 15 minutes, shorten or skip slides 6, 8, 10 and 12.
Updated 2026-10-31: Phase 5 now uses CB-Dock2 instead of LightDock.
[Brackets] are cues for you, not words to say.

---

## Slide 1. AI-Driven Capture Ligand Discovery (about 1 min)

Good morning everyone. Today I'll present our AI-driven pipeline for discovering capture ligands.

The goal is simple to state. We want a molecule that grabs one specific form of a peptide, so it can be fixed on an ELISA plate and used to detect that peptide in a blood sample.

The hard part is the word "specific". Take tau. In blood, tau exists in many forms, and they share almost the same sequence. The disease signal can be a single phosphate group on one residue. [point to the two sequences] These two peptides are identical except for that one phosphate. An antibody raised against tau catches both, so it can't tell us which one was there. We need a binder that sees the phosphate.

Testing thousands of candidate molecules in the lab is slow and expensive. So the idea is to narrow the list on the computer first, and send only the best few to the lab.

The team built the first three phases. My part is Phase 4, alignment and rescoring, which I built and tested, and Phase 5, docking, which I have planned around CB-Dock2.

## Slide 2. The pipeline: a five-phase funnel (about 1 min)

The whole pipeline rests on one idea: molecules stick together because their surfaces fit. A bump meets a dip, a positive charge meets a negative one, and water-avoiding patches meet each other.

The easiest way to picture it is a lock and key. [walk down the funnel] Phase 1 builds the lock: we predict the 3D shape of the target peptide. Phase 2 maps the lock's bumps and charges. Phase 3 searches a catalogue of keys for ones whose profile matches, and keeps about one to two thousand. Phase 4, my part, actually tries each shortlisted key in the lock and scores the fit, keeping the top 10 to 50. Phase 5 docks the best few and estimates how tightly each key holds.

Each step is slower but more precise than the one before, which is why the list gets shorter as we go down.

## Slide 3. Phases 1 to 3 in brief (about 1.5 min)

Very briefly, the team's part.

In Phase 1, ESMFold predicts the peptide's 3D structure from its sequence, because most peptide forms have no experimental structure. The output is a PDB file.

In Phase 2, MaSIF wraps the peptide in a surface mesh and records five features at every surface point: two describing shape, and three describing chemistry, which are hydrophobicity, charge and hydrogen bonding. Then it cuts a circular patch of 12 Å around every point. That's roughly the size of a typical contact between two proteins.

In Phase 3, a pretrained network turns each patch into a fingerprint, a short list of numbers. The target is "flipped" so that its fingerprint describes the ideal partner, not itself. Then we compare fingerprints and keep the closest matches.

One small clarification, since the project document describes the flip as multiplying the output by minus one. In the MaSIF code the flip is actually applied to the input features before the network, and MaSIF writes the flipped fingerprints for us, so we use those directly.

The key point is this: matching fingerprints tell us two surfaces look complementary. They don't tell us the molecules can actually be placed together in 3D. That's what Phase 4 checks.

---

## Slide 4. Phase 4: purpose, inputs and outputs (about 45 sec)

So, my part. Phase 4 asks a stricter question than Phase 3: can this binder really sit against the target in 3D, touching it, facing it, and chemically matching it? And if so, how good is that placement?

[point to inputs] It takes what Phases 2 and 3 produce: the surfaces, the fingerprints, the patch files and the binder structures. [point to outputs] It gives back a ranked top 10 to 50, the exact movement that places each binder on the target, and the binder structures already moved into position, ready for docking in Phase 5.

The code is adapted from MaSIF's own second-stage alignment, which I'll walk through step by step.

## Slide 5. Step 4a: choosing where on the target to bind (about 1 min)

Every alignment starts from one point on the target surface, the centre of the patch we want a partner for.

In the original MaSIF benchmark, this point is chosen using the known partner from the crystal structure. That's fine for a benchmark, where the question is "can we rediscover a known answer". But for discovery it would be circular: we'd be using the partner we're trying to find. And for a single peptide on its own, those files don't even exist.

So in my version, the centre is an input. Either we give it, or the script spreads several centres evenly across the surface. For a phosphopeptide the natural choice is the region around the phosphate, because that's what we want the binder to recognise.

I'd say this is the most important human decision in Phase 4. A binder can only be found for the patch we look at.

## Slide 6. Step 4b: building the two patches (about 45 sec)

Next, the two patches are built as point clouds. Each point has a normal, which is just an arrow pointing straight out of the surface.

Two small things happen here, both kept from MaSIF. First, points are pushed 0.25 Å outward, which helps the surfaces line up. Second, the target's normals are flipped. When two surfaces touch, their arrows point at each other, in opposite directions. Flipping the target's arrows means "facing each other" becomes "pointing the same way", which is what the alignment code expects.

## Slide 7. Step 4c: RANSAC, rough placement (about 1.5 min)

Now the real alignment. We need the rigid motion, a rotation plus a shift, that places the binder patch onto the target patch.

The problem is that most fingerprint matches between individual points are wrong. If we fitted all of them at once, the wrong ones would pull the answer off.

RANSAC solves this by guessing. [follow the panels] It picks three random points on the binder, finds target points with similar fingerprints, and calculates the motion that would bring those three together. Then it applies that motion to the whole patch and counts how many points land within 1 Å of the target. It does this about two thousand times and keeps the best one. It only needs one lucky draw where all three matches are correct.

To save time, bad guesses are thrown out early. The strongest check is the triangle check: a rigid motion can't stretch distances, so if the triangle on the binder and the triangle on the target have different side lengths, the match is wrong. [point to the crossed-out triangle]

## Slide 8. Step 4d: ICP, fine placement (about 45 sec)

RANSAC gets us into the right area. ICP, iterative closest point, then polishes the fit.

It repeats a simple loop: match each binder point to the nearest point on the target, work out a small correction, apply it, and repeat until nothing changes. We use the point-to-plane version, which pulls each point towards the target's surface rather than towards a single point, so it converges faster and more accurately.

ICP on its own can get stuck in the wrong place, which is why RANSAC must come first. RANSAC finds the right region, ICP tightens the fit.

---

## Slide 9. Step 4e: scoring the placement, the three features (about 1 min)

Once a binder is placed, we need to judge whether it's a real binding mode or just two surfaces touching by chance. For that, MaSIF has a second, small pretrained network.

[point to the three arrows] For each contact point, up to 200 of them, it reads three numbers. First, how close the binder is to the target there, so how tightly the surfaces touch. Second, how well the fingerprints match at that spot, so whether the chemistry is compatible. Third, whether the two surfaces face each other, measured by the angle between their arrows.

From these it gives a score between 0 and 1: the probability that this is a true binding placement. The network was trained by the MaSIF authors on real protein interfaces, so we didn't need to train anything.

## Slide 10. Step 4e: inside the scoring network (about 1 min)

[optional slide, shorten if time is tight]

Briefly, how the network works. The first six layers look at each contact point on its own, so the network learns what one good contact point looks like. Then it averages over all the points to get one overall judgement, and a few final layers turn that into the score.

The averaging has a nice property: the result doesn't depend on the order of the points or how many there are. That's the right design for a set of contacts, and it's the same idea used in PointNet.

The original network runs in TensorFlow. I rewrote it in numpy using the same trained weights, so Phase 4 only needs a few standard Python libraries. I'll show in a moment that the two versions give the same answers.

## Slide 11. Step 4f: ranking, outputs, and what I changed (about 1.5 min)

Finally, the placements are sorted by score and the top 10 to 50 are kept. For each one, the program saves the score and fit quality in a table, the exact 4 by 4 movement matrix, and the binder structure already moved into place for Phase 5.

[point to the table] On the left is what I kept identical to MaSIF: how the patches are built, all the RANSAC and ICP settings, the three scoring features and the pretrained scorer.

On the right is what I changed and why. The original was a benchmark loop over known complexes; mine takes one target and a list of binders. The patch centre is now chosen by us, as I explained. I removed a random rotation that the original applies only to test itself. And I updated it to the current version of the open3d library. That library changed its RANSAC settings, so I had to choose one value, a confidence of 0.999. That's the one place where results could differ slightly from the published MaSIF numbers, and I want to be upfront about it.

## Slide 12. Phase 4 verification: the scorer matches the original (about 45 sec)

Two checks on the code. First, the scorer.

I rebuilt the original TensorFlow model, loaded the same weights into it and into my numpy version, and gave both the same five random inputs. The largest difference between their outputs was 5.7 times 10 to the minus 8. That's just normal rounding, so the numpy version reproduces the original network.

## Slide 13. Phase 4 verification: synthetic test with a known answer (about 1.5 min)

Second, the whole Phase 4 pipeline. Since the team's Phase 2 and 3 output isn't available yet, I built a test where I know the right answer.

I made a bumpy target surface, a binder that fits it perfectly, and moved that binder by a hidden random rotation and shift. I added three random decoy surfaces. The program had to find the true binder among the decoys and work out how it had been moved.

[point to the chart] It ranked the true binder first with a score of 1.000. It undid the hidden movement to within 0.67 Å. And the decoys scored at most 0.021, with a median of 0.0002, so essentially zero.

I want to be clear about what this shows. It shows the code works: RANSAC, ICP and the scorer work together correctly. It doesn't yet show how well Phase 4 ranks real binders for real peptides. That needs real data, and I'll come to the plan for that.

## Slide 14. How to read the Phase 4 score (about 45 sec)

One important point about interpretation. The score ranks how well two surfaces fit in shape, chemistry and orientation. It is not a binding energy, it's not a measured affinity, and it's not the probability that a binder will work in an ELISA.

It ignores things like water at the interface and how flexible the molecules are, which matter a lot for real binding. Also, RANSAC is random, so the result can vary slightly between runs. The seed is fixed by default, and we should repeat runs with different seeds to check the ranking is stable.

Estimating how strongly a binder actually holds is the job of Phase 5.

---

## Slide 15. Phase 5: why docking is needed (about 1 min)

Phase 5 is planned, not run yet, so I'll describe the plan.

Phase 4 only reasons about surfaces. Real binding also depends on flexibility, since side chains and loops move, on water being pushed out of the interface, and on entropy, because binding freezes motion. Docking uses an energy function that accounts for these.

Phase 4 still has to come first, for a practical reason as well as a scientific one. It cuts thousands of candidates down to a few dozen, and as you'll see on the next slide, the tool we'll use is a web server where each candidate is submitted as its own job.

## Slide 16. The tool: CB-Dock2 (about 1.5 min)

On your suggestion, we'll use CB-Dock2 rather than LightDock.

CB-Dock2 is a free web server for protein-ligand blind docking. "Blind" means we don't tell it where the binding site is. [follow the diagram] It scans the receptor's surface for concave regions, pockets and grooves, ranks them by size, and docks into the top five. For each cavity it draws a box and runs AutoDock Vina, with the ligand flexible and the receptor held rigid. CB-Dock2 also adds template-based docking: if a similar complex is already known, it fits the ligand using that as a guide.

We upload the receptor as a PDB file and the ligand as an SDF, MOL2 or PDB file, or even as a SMILES string. It gives back a ranked table of Vina scores in kcal per mol, which cavity each pose used, the contact residues, a 3D viewer, and downloadable pose files.

On accuracy: the original CB-Dock put the top pose within 2 Å of the crystal pose for 69.4% of a standard benchmark, compared with 38.8% for ordinary blind docking, and CB-Dock2 reports about 85%. Each job takes around a minute of compute.

## Slide 17. How we use CB-Dock2 in the pipeline (about 1.5 min)

Switching to CB-Dock2 changes Phase 5 more than it might look, in two ways.

First, the roles are reversed. In Phases 1 to 4 the peptide is the target and we search for binders. But a peptide of seven to thirteen residues has almost no pocket, so cavity detection on it would find nothing useful. So here the binder protein becomes the receptor and the target peptide becomes the ligand. That actually matches the biology of our benchmarks: the p53 peptide sits in a cleft on MDM2, and the phospho-peptide sits in a groove on 14-3-3.

Second, CB-Dock2 can't be restrained to a chosen site. My earlier plan was to start from the Phase 4 pose and refine it. Instead, Phase 5 now becomes an independent check. We let CB-Dock2 search blindly, then ask whether it landed where Phase 4 predicted. If two methods that work in completely different ways agree, that agreement is real evidence.

[point to the preparation steps] In practice: clean both structures, add hydrogens at pH 7.4, keep the phosphate, convert the ligand with Open Babel, and record from the Phase 4 pose which residues are within 5 Å across the interface. That residue list is the prediction we test.

## Slide 18. CB-Dock2: caveats and checks (about 1.5 min)

I should be open that CB-Dock2 is built for small drug-like molecules, so our use is at the edge of its range. Four points.

Peptides have many rotatable bonds, and AutoDock-based tools limit how many can move. A short peptide like the 1YWT one is fine; the thirteen-residue p53 peptide is near the limit, so we may need to trim it to the residues that actually make contact.

Second, and most important for us, Vina's scoring has no explicit electrostatics term. Charge enters only indirectly, through hydrogen bonding. The phosphate is exactly the feature we need the binder to recognise, so Vina may not reward the right phospho-specific pose as strongly as it should. That's worth us discussing.

Third, the receptor is held rigid, so induced fit isn't modelled. And fourth, if a binder is itself a small molecule or macrocycle, neither partner makes a good receptor, and CB-Dock2 is a poor fit there. For that case a local Vina run, with a box placed using the Phase 4 pose, would be better.

[point to the checks] We'll check the results three ways: does CB-Dock2 agree with the Phase 4 site; can the pipeline rediscover the known 1YCR and 1YWT complexes; and do binders that shouldn't work score worse, which is our only real evidence of specificity.

---

## Slide 19. Benchmark so far: 1YCR and 1YWT (about 1 min)

Here's what the team's earlier docking benchmark shows. These runs used LightDock, before the switch to CB-Dock2, so I'm showing them as prior work; rerunning these two complexes through CB-Dock2 is the natural first test of the new route. 1YCR is the p53 peptide bound to MDM2, and 1YWT is a phosphorylated Raf-1 peptide bound to 14-3-3.

The docked peptides came within 2.673 Å of the crystal structure for 1YCR and 2.305 Å for 1YWT. Both are under the usual 3 Å threshold for a correct binding mode, which is encouraging.

There's one open issue I want to raise myself. All ten top poses gave exactly the same RMSD, which suggests the ten pose files may be identical. If so, only one pose counts as evidence and the ranking of poses doesn't tell us anything. [update this line once the files are checked: either "I checked, and the poses are different" or "I checked, and they are identical, so we will rerun the docking"]

## Slide 20. Limitations (about 1.5 min)

I want to be open about the limitations.

The predicted peptide shape may not be the shape it has when bound, because short peptides are often floppy and only take a fixed shape on binding.

The most important unknown is the phosphate. The charge tools in Phase 2 look up atoms by residue name. If they don't recognise phosphorylated residues, the phosphate could be dropped or given no charge, and that would erase the very signal we're trying to detect. This has to be confirmed.

MaSIF's networks were trained on protein-protein interfaces, not short peptides. And a very short peptide may be smaller than one 12 Å patch, so all its patches look nearly the same.

Phase 4 hasn't run on real MaSIF output yet, and Phase 5 hasn't run on Phase 4 output. And in general, docking scores only roughly predict how strongly something binds in the lab.

## Slide 21. Next steps (about 1 min)

So, next steps, in order of priority.

First, a positive control. We run Phases 2 to 4 on 1YCR, with the p53 peptide as the target and MDM2 as a binder. MDM2 should come out on top, in a pose close to the crystal structure. Until that works, Phase 4 isn't validated on real data.

Second, confirm the phosphate atoms and their charge survive Phase 2. Third, save ESMFold's confidence score and try several peptide shapes instead of one. Fourth, resolve the identical-pose question in the docking benchmark. And fifth, confirm what kinds of binders are in the library, then run Phase 5 on the Phase 4 top hits, with negative controls.

## Slide 22. Summary (about 45 sec)

To sum up. We want a capture ligand for one specific peptide form. Phases 1 to 3 shortlist binders by matching surface fingerprints. Phase 4, which I built and verified on test data, fits each candidate in 3D and scores it, narrowing the list to 10 to 50. Phase 5, which I've planned around CB-Dock2, will dock the best ones and independently check whether they bind where Phase 4 predicted.

The final output is a short list of candidates with predicted bound structures. But the real answer will always come from the lab. The pipeline's job is to decide which experiments to run first.

Thank you. I'm happy to take questions.

---

# Q&A cheat sheet

**Why not just dock every binder?**
Docking is slow. Phases 2 to 4 cut thousands of candidates down to a few dozen first.

**Why use MaSIF instead of training our own model?**
It's published, pretrained, and covers the surface, search and alignment steps we need. No training data or GPU time required.

**What's new in our work compared with MaSIF?**
The ESMFold front end, handling of modified residues, our own binder library, a single-peptide workflow instead of benchmark pairs, and the docking stage.

**How do you know Phase 4 works?**
The code is verified: the scorer matches the original to 5.7e-8, and the synthetic test found the true binder and its position. The real-data check is the 1YCR positive control, which is the next step.

**Is the Phase 4 score a binding affinity?**
No. It's a relative ranking of surface fit. Binding strength comes from Phase 5, and the true answer from the lab.

**Why is the peptide the ligand in Phase 5 when it was the target in Phase 4?**
CB-Dock2 docks a flexible ligand into cavities on a rigid receptor. A short peptide has no cavity, so the binder protein has to be the receptor. It matches the biology: the peptide sits in a pocket on the binder.

**Can CB-Dock2 do protein-protein docking?**
It is a protein-ligand server. For two large proteins it is not the right tool, and I would use a dedicated protein-protein method instead.

**Is the Vina score a binding affinity?**
No. It is a relative ranking, in kcal per mol, produced by a rigid-receptor scoring function with no explicit electrostatics. It orders candidates; it does not measure affinity.

**Why choose the patch centre by hand?**
A lone peptide has no known partner, so the automatic method MaSIF uses for benchmarks doesn't apply. The region around the phosphate is the biologically meaningful choice.

**What if the predicted peptide structure is wrong?**
That's the biggest caveat. We plan to record ESMFold's confidence score and run several shapes. Where an experimental structure exists, we use it.

**What does RMSD mean, and what's good?**
The average distance between matching atoms in two structures, in Å. Under about 2 to 3 Å usually means the same binding mode.
