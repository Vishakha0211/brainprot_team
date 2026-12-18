# Short script: what I did (Phases 4 and 5)

A condensed version of `Presentation_script.md`, focused on my own work. About 5 to 6 minutes spoken.
Use this for a short slot, a progress update, or as the "what did you actually do" answer.

---

## Lead-in: the problem and the first three phases (about 1 min)

We want a molecule that captures one specific form of a peptide, so it can be fixed on an ELISA plate and used to detect that peptide in blood. The difficulty is specificity: tau in blood exists in many forms that share almost the same sequence, and the disease signal can be a single phosphate group. An antibody against tau catches every form, so it tells us nothing about which form was there.

Testing thousands of candidate molecules in the lab is slow, so we narrow the list on the computer. The pipeline has five phases. The team built the first three: Phase 1 predicts the peptide's 3D shape with ESMFold, Phase 2 maps the shape and chemistry of its surface, and Phase 3 compares surface fingerprints to shortlist about one to two thousand candidate patches.

That shortlist is where my work starts. Matching fingerprints tell us two surfaces look complementary. They do not tell us the molecules can actually be placed together in 3D. That is what Phase 4 checks.

## What I built: Phase 4 (about 2 min)

Phase 4 takes each shortlisted binder and asks whether it can genuinely sit against the target, then scores how good that placement is.

It works in four steps. First, we choose where on the target to bind, a centre point on its surface. Second, RANSAC finds a rough placement: it repeatedly picks three points on the binder, matches them to target points with similar fingerprints, and calculates the motion that would bring them together, keeping whichever guess puts the most points in contact. Third, ICP polishes that placement until the two surfaces fit snugly. Fourth, a small pretrained network scores the result, using three numbers at each contact point: how close the surfaces are, how well their fingerprints match, and whether they face each other. The output is a score between 0 and 1.

The program then ranks the candidates, keeps the top 10 to 50, and saves each binder's structure already moved into position, ready for docking.

I adapted this from MaSIF's own alignment code and kept all its parameters identical, so results stay comparable. Four things I had to change. The original loops over known complexes and uses the known partner to pick the target patch; that would be circular for discovery, and for a lone peptide those files do not even exist, so the patch centre became an input. I removed a random rotation the original applies only to test itself. I updated it to the current open3d library. And I rewrote the scoring network in numpy so it runs without TensorFlow.

## What I verified (about 1 min)

Two checks.

First, the scorer. I loaded the same pretrained weights into the original TensorFlow model and into my numpy version, gave both the same inputs, and the largest difference was 5.7 times ten to the minus eight. So the rewrite reproduces the original exactly.

Second, the whole stage. Since Phases 2 and 3 have not produced real output yet, I built a test where I knew the answer: a target surface, a binder that fits it, moved by a hidden random motion, plus three random decoys. The program ranked the true binder first with a score of 1.000, undid the hidden motion to within 0.67 Å, and scored the decoys at most 0.021.

I want to be clear about what that shows. It shows the code works. It does not yet show how well Phase 4 ranks real binders for real peptides, because it has never seen real MaSIF data. The next step is a positive control on 1YCR: MDM2 should come out top for the p53 peptide.

## What I planned: Phase 5 with CB-Dock2 (about 1.5 min)

Phase 4 only reasons about surfaces. It ignores flexibility, water pushed out of the interface, and entropy. Docking adds that physics, so Phase 5 docks the best candidates.

Following your suggestion, the plan uses CB-Dock2 rather than LightDock. It is a free web server for protein-ligand blind docking: it finds cavities on the receptor surface, ranks them, and runs AutoDock Vina in the top five, with the ligand flexible and the receptor rigid.

Switching to it changes the stage in two ways. First, the roles reverse: a peptide of seven to thirteen residues has no cavity to dock into, so the binder protein becomes the receptor and the target peptide becomes the ligand. That matches the biology of our benchmarks, where the peptide sits in a pocket on its partner. Second, CB-Dock2 cannot be restrained to a chosen site, so Phase 5 is no longer about refining the Phase 4 pose. It becomes an independent check: we let it search blindly, then ask whether it landed where Phase 4 predicted. Two methods that work differently agreeing is useful evidence.

I have written the full plan and a requirements checklist, but no Phase 5 results yet, since it runs after Phase 4 on real data. Two caveats worth discussing: peptides sit near AutoDock's torsion limit, and Vina has no explicit electrostatics term, so a phosphate-driven interaction may be under-scored. The phosphate is exactly the feature we need the binder to recognise.

## Where things stand (about 30 sec)

To summarise my part: Phase 4 is built and verified on test data, with the code and a full write-up of every parameter and change. Phase 5 is planned in detail with CB-Dock2, with requirements and procedure written out. Neither has run on real data yet, because that waits on Phases 2 and 3. The first real milestone is the 1YCR control.
