# Phase 4 placements on 1YCR_A -- written by make_pymol_session.py
# C:\Users\visha\OneDrive\Desktop\bio\phase2_3_export\phase4_out_1YCR
reinitialize
cd C:\Users\visha\OneDrive\Desktop\bio\phase2_3_export\phase4_out_1YCR\pymol
bg_color white
set cartoon_transparency, 0
set ray_opaque_background, 0
set two_sided_lighting, on

# 1YCR_A (target peptide) -- the frame everything else is shown in
load target_1YCR_A.pdb, target_1YCR_A
set_color c_target_1YCR_A, [0.878, 0.627, 0.000]
color c_target_1YCR_A, target_1YCR_A
hide everything, target_1YCR_A
show cartoon, target_1YCR_A
show sticks, target_1YCR_A
set cartoon_transparency, 0, target_1YCR_A

# rank 1 — MUL1Q969V5_A -- CNN score 0.699, binder vertex 8860, target centre 412
load r1_MUL1Q969V5_A.pdb, r1_MUL1Q969V5_A
set_color c_r1_MUL1Q969V5_A, [0.184, 0.435, 0.859]
color c_r1_MUL1Q969V5_A, r1_MUL1Q969V5_A
hide everything, r1_MUL1Q969V5_A
show cartoon, r1_MUL1Q969V5_A

# rank 2 — MUL1Q969V5_A -- CNN score 0.676, binder vertex 3835, target centre 412
load r2_MUL1Q969V5_A.pdb, r2_MUL1Q969V5_A
set_color c_r2_MUL1Q969V5_A, [0.090, 0.635, 0.635]
color c_r2_MUL1Q969V5_A, r2_MUL1Q969V5_A
hide everything, r2_MUL1Q969V5_A
show cartoon, r2_MUL1Q969V5_A
disable r2_MUL1Q969V5_A

# rank 3 — RPA70P27694_A -- CNN score 0.601, binder vertex 13839, target centre 583
load r3_RPA70P27694_A.pdb, r3_RPA70P27694_A
set_color c_r3_RPA70P27694_A, [0.788, 0.451, 0.106]
color c_r3_RPA70P27694_A, r3_RPA70P27694_A
hide everything, r3_RPA70P27694_A
show cartoon, r3_RPA70P27694_A
disable r3_RPA70P27694_A

# rank 4 — MUL1Q969V5_A -- CNN score 0.500, binder vertex 1969, target centre 412
load r4_MUL1Q969V5_A.pdb, r4_MUL1Q969V5_A
set_color c_r4_MUL1Q969V5_A, [0.557, 0.357, 0.816]
color c_r4_MUL1Q969V5_A, r4_MUL1Q969V5_A
hide everything, r4_MUL1Q969V5_A
show cartoon, r4_MUL1Q969V5_A
disable r4_MUL1Q969V5_A

# rank 5 — MDM2Q00987_A -- CNN score 0.407, binder vertex 15727, target centre 583
load r5_MDM2Q00987_A.pdb, r5_MDM2Q00987_A
set_color c_r5_MDM2Q00987_A, [0.800, 0.294, 0.388]
color c_r5_MDM2Q00987_A, r5_MDM2Q00987_A
hide everything, r5_MDM2Q00987_A
show cartoon, r5_MDM2Q00987_A
disable r5_MDM2Q00987_A

# rank 251 — MDM2Q00987_A -- CNN score 0.015, binder vertex 13597, target centre 475 — closest to the crystal mode (14.2 A interface RMSD)
load r251_MDM2Q00987_A.pdb, r251_MDM2Q00987_A
set_color c_r251_MDM2Q00987_A, [0.247, 0.561, 0.310]
color c_r251_MDM2Q00987_A, r251_MDM2Q00987_A
hide everything, r251_MDM2Q00987_A
show cartoon, r251_MDM2Q00987_A
disable r251_MDM2Q00987_A

# crystal binder — THE ANSWER -- the experimental binder, moved into this frame by superposing the crystal peptide on the predicted one
load ANSWER_crystal_binder.pdb, ANSWER_crystal_binder
set_color c_ANSWER_crystal_binder, [0.067, 0.067, 0.067]
color c_ANSWER_crystal_binder, ANSWER_crystal_binder
hide everything, ANSWER_crystal_binder
show cartoon, ANSWER_crystal_binder
set cartoon_transparency, 0.45, ANSWER_crystal_binder

# crystal peptide (superposition check) -- 2.67 A CA RMSD against the predicted peptide (crystal chain is a substring of the predicted sequence at offset 2)
load crystal_peptide_check.pdb, crystal_peptide_check
set_color c_crystal_peptide_check, [0.467, 0.467, 0.467]
color c_crystal_peptide_check, crystal_peptide_check
hide everything, crystal_peptide_check
show cartoon, crystal_peptide_check
set cartoon_transparency, 0.45, crystal_peptide_check
disable crystal_peptide_check

set cartoon_side_chain_helper, on
orient target_1YCR_A
zoom visible, 5
deselect

# The target peptide is the frame. ANSWER_crystal_binder is where the
# real binder sits. A placement is right only if it lands on it.
print 'loaded 9 objects -- use the right-hand panel to toggle them'
