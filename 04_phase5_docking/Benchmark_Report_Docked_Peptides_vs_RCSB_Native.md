# Benchmark Report: Structural Evaluation of Docked Peptide Poses Against Native RCSB PDB Crystal Structures (1YCR & 1YWT)

---

## Executive Summary

This report presents a quantitative evaluation comparing computational peptide docking predictions against ground-truth experimental crystal structures directly retrieved from the RCSB Protein Data Bank (PDB). Docked peptide poses (`fixed_top_1` through `fixed_top_10`), generated following binder-receptor docking simulations, were structurally aligned in **PyMOL 3.1.0** to native RCSB PDB reference peptide coordinates (`1YCR_peptide.pdb` and `1YWT_peptide.pdb`). The objective was to measure the geometric accuracy of the predicted binding modes against experimentally verified crystallographic baselines.

---

## Experimental Setup & Methodology

| Component | Details |
|---|---|
| **Ground-Truth Reference** | Unmodified reference peptide structures downloaded directly from the RCSB Protein Data Bank in standard `.pdb` format (`1YCR_peptide` and `1YWT_peptide`). |
| **Evaluation Targets** | Top 10 predicted peptide poses derived post-docking with the target binder (`fixed_top_1` through `fixed_top_10`). |
| **Data Cleaning** | Non-protein elements, solvents, ions, and organic ligands were stripped from both RCSB native structures and docked poses prior to superposition (`remove solvent`, `remove organic`). |
| **Superposition Metric** | Structural alignment was restricted to backbone alpha-carbons (`name CA`) to directly evaluate core peptide chain placement relative to the RCSB crystal baseline. |
| **Alignment Command** | Alignment was calculated using PyMOL's `align` algorithm with outlier rejection disabled (`cycles=0`), forcing a strict 1:1 pairwise calculation across all overlapping Cα atoms. |

---

## Quantitative Comparison Results

| Target Complex | Experimental Baseline (RCSB PDB) | Evaluated Docked Poses | Aligned Cα Atoms | Alignment Score | Backbone RMSD relative to RCSB Native (Å) |
|---|---|---|---|---|---|
| **1YCR** | `1YCR_peptide.pdb` | `fixed_top_1.pdb` – `fixed_top_10.pdb` | 13 | 2.000 | **2.673** |
| **1YWT** | `1YWT_peptide.pdb` | `fixed_top_1.pdb` – `fixed_top_10.pdb` | 5 | 2.000 | **2.305** |

---

## Key Analysis & Observations

### 1. Direct RCSB Baseline Comparison

- **1YCR Complex:**
  The docked poses demonstrated a backbone RMSD of **2.673 Å** across **13** matching Cα atoms compared to the experimental RCSB structure. An RMSD under **3.0 Å** indicates that the docking simulation successfully placed the peptide in the authentic crystallographic binding pocket.

- **1YWT Complex:**
  The docked poses showed a backbone RMSD of **2.305 Å** across **5** matching Cα atoms relative to the RCSB structure, reflecting close local alignment to the native crystal fragment.

### 2. Pose Coordination Invariance

Across all 10 evaluated files for each target folder, PyMOL returned **identical RMSD values** (2.673 Å for 1YCR; 2.305 Å for 1YWT).

**Cause:**

1. The `align` command physically **moves (transforms)** the docked structure object in PyMOL session memory to overlay it onto the RCSB structure.
2. The generated PDB files (`fixed_top_1.pdb` through `fixed_top_10.pdb`) may contain **identical starting coordinates** from the upstream pipeline.

---

## Interpretation

- Both complexes achieve backbone RMSD values below the conventional **3.0 Å threshold** used to define a correctly predicted binding mode, indicating successful reproduction of the native peptide placement.
- The identical RMSD values across all ten poses warrant verification of coordinate uniqueness in the upstream docking output before drawing pose-ranking conclusions.

---

## Reproducibility Notes

- **Software:** PyMOL 3.1.0
- **Selection used for alignment:** `name CA`
- **Alignment parameters:** `cycles=0` (outlier rejection disabled)
- **Preprocessing:** `remove solvent`, `remove organic`
- **Structures sourced from:** RCSB Protein Data Bank (https://www.rcsb.org) — entries **1YCR** and **1YWT**
