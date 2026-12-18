"""
AIPDx Step 1: Comprehensive Sequence Discrepancy Analysis
Analyzes all 3 benchmark complexes and documents expected vs observed data.
"""

import json
import numpy as np
import biotite.structure.io.general as bio_io
from pathlib import Path

# Configuration
RAW_DIR = Path("data/raw")

# Expected sequences from LITERATURE (reference data)
REFERENCE_DATA = {
    "1YCR": {
        "pdb_id": "1YCR",
        "complex_name": "p53-MDM2",
        "peptide_name": "p53 transactivation peptide",
        "binder_name": "MDM2",
        "expected_peptide_seq": "ETFSDLWKLLPEN",
        "expected_peptide_length": 13,
        "peptide_chain": "B",
        "binder_chain": "A",
        "ptm": "None",
        "affinity": "600 nM",
        "affinity_source": "Kussie et al., 1996",
        "reference_source": "PDB 1YCR annotation + UniProt Q00987"
    },
    "1KL5": {
        "pdb_id": "1KL5",
        "complex_name": "Strep-tag II-Strep-Tactin",
        "peptide_name": "Strep-tag II peptide",
        "binder_name": "Strep-Tactin (Streptavidin)",
        "expected_peptide_seq": "WSHPQFEK",
        "expected_peptide_length": 8,
        "peptide_chains": ["E", "F", "G", "H"],
        "binder_chains": ["A", "B", "C", "D"],
        "ptm": "None",
        "affinity": "Not available",
        "affinity_source": "Skerra et al.",
        "reference_source": "PDB 1KL5 COMPND annotation + UniProt P22629"
    },
    "1YWT": {
        "pdb_id": "1YWT",
        "complex_name": "Raf-1-14-3-3",
        "peptide_name": "Phosphorylated Raf-1 peptide",
        "binder_name": "14-3-3 protein eta",
        "expected_peptide_seq": "RLSYpSTP",
        "expected_peptide_length": 8,
        "peptide_chain": "C",
        "binder_chain": "A",
        "ptm": "Phosphorylated serine (SEP)",
        "affinity": "100 nM",
        "affinity_source": "Yaffe et al., 1997",
        "reference_source": "PDB 1YWT annotation + UniProt Q04917"
    }
}

# 3-letter to 1-letter amino acid mapping
AA_3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLU': 'E', 'GLN': 'Q', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
    'SEP': 'S'  # Phosphoserine
}


def load_structure(pdb_id):
    """Load structure from raw CIF file."""
    filepath = RAW_DIR / f"{pdb_id.lower()}.cif"
    return bio_io.load_structure(str(filepath), model=1)


def extract_chain_sequence(structure, chain_id):
    """Extract amino acid sequence from a specific chain."""
    mask = structure.chain_id == chain_id
    chain_struct = structure[mask]
    
    if len(chain_struct) == 0:
        return "", []
    
    # Get residues in order
    res_ids = np.unique(chain_struct.res_id)
    sequence = []
    residue_details = []
    
    for res_id in res_ids:
        res_mask = chain_struct.res_id == res_id
        res_name = chain_struct.res_name[res_mask][0]
        residue_details.append(res_name)
        
        if res_name in AA_3TO1:
            sequence.append(AA_3TO1[res_name])
        elif res_name == "HOH":
            sequence.append("*")  # Water marker
        else:
            sequence.append("?")  # Unknown
    
    return "".join(sequence), residue_details


def analyze_1YCR(ref_data):
    """Analyze 1YCR complex."""
    print(f"\n{'='*70}")
    print(f"ANALYZING: 1YCR - {ref_data['complex_name']}")
    print(f"{'='*70}")
    
    struct = load_structure("1YCR")
    print(f"\n1. STRUCTURE INFO")
    print(f"   Total atoms: {len(struct)}")
    print(f"   Chains: {np.unique(struct.chain_id)}")
    
    print(f"\n2. CHAIN ASSIGNMENTS")
    print(f"   Binder: Chain A (MDM2)")
    print(f"   Peptide: Chain B (p53 peptide)")
    
    # Extract peptide sequence
    peptide_seq, peptide_residues = extract_chain_sequence(struct, "B")
    binder_seq, binder_residues = extract_chain_sequence(struct, "A")
    
    print(f"\n3. PEPTIDE ANALYSIS (Chain B)")
    print(f"   Expected: {ref_data['expected_peptide_seq']} ({ref_data['expected_peptide_length']} aa)")
    print(f"   Observed: {peptide_seq} ({len(peptide_residues)} residues)")
    print(f"   Residues: {peptide_residues}")
    
    # Compare
    expected = ref_data['expected_peptide_seq']
    missing = []
    for i, aa in enumerate(expected):
        if i >= len(peptide_seq) or peptide_seq[i] != aa:
            missing.append((i+1, aa))
    
    print(f"\n4. DISCREPANCY")
    if missing:
        print(f"   MISSING: {len(missing)} residues")
        for pos, aa in missing:
            print(f"     Position {pos}: {aa}")
    else:
        print(f"   NO DISCREPANCY - Sequence matches expected")
    
    return {
        "pdb_id": "1YCR",
        "expected": expected,
        "observed": peptide_seq,
        "missing": missing,
        "complete": len(missing) == 0
    }


def analyze_1KL5(ref_data):
    """Analyze 1KL5 complex."""
    print(f"\n{'='*70}")
    print(f"ANALYZING: 1KL5 - {ref_data['complex_name']}")
    print(f"{'='*70}")
    
    struct = load_structure("1KL5")
    print(f"\n1. STRUCTURE INFO")
    print(f"   Total atoms: {len(struct)}")
    print(f"   Chains: {np.unique(struct.chain_id)}")
    
    print(f"\n2. CHAIN ASSIGNMENTS (from PDB COMPND)")
    print(f"   Binder chains: A, B, C, D (Strep-Tactin tetramer)")
    print(f"   Peptide chains: E, F, G, H (Strep-tag II)")
    
    print(f"\n3. PEPTIDE CHAINS ANALYSIS")
    print(f"   Expected: {ref_data['expected_peptide_seq']} ({ref_data['expected_peptide_length']} aa)")
    print()
    
    chain_results = {}
    for chain_id in ['E', 'F', 'G', 'H']:
        seq, residues = extract_chain_sequence(struct, chain_id)
        seq_filtered = seq.replace("*", "")
        
        chain_results[chain_id] = {
            "full": seq,
            "filtered": seq_filtered,
            "length": len(seq_filtered),
            "has_hoh": "*" in seq
        }
        
        print(f"   Chain {chain_id}:")
        print(f"     Residues: {len(residues)} ({residues})")
        print(f"     Full: {seq}")
        print(f"     Filtered: {seq_filtered}")
        print(f"     Length: {len(seq_filtered)} aa")
        print()
    
    # Find best chain
    best_chain = max(chain_results.keys(), key=lambda x: chain_results[x]['length'])
    best_seq = chain_results[best_chain]['filtered']
    
    print(f"4. BEST CHAIN: {best_chain}")
    print(f"   Observed: {best_seq}")
    
    # Compare
    expected = ref_data['expected_peptide_seq']
    missing = []
    for i, aa in enumerate(expected):
        if i >= len(best_seq) or best_seq[i] != aa:
            missing.append((i+1, aa))
    
    print(f"\n5. DISCREPANCY")
    if missing:
        print(f"   MISSING: {len(missing)} residues")
        for pos, aa in missing:
            print(f"     Position {pos}: {aa}")
        print(f"\n   NOTE: PDB file has partial sequence only!")
        print(f"   Use expected sequence ({expected}) for design work")
    else:
        print(f"   NO DISCREPANCY")
    
    return {
        "pdb_id": "1KL5",
        "expected": expected,
        "observed": best_seq,
        "missing": missing,
        "complete": len(missing) == 0
    }


def analyze_1YWT(ref_data):
    """Analyze 1YWT complex."""
    print(f"\n{'='*70}")
    print(f"ANALYZING: 1YWT - {ref_data['complex_name']}")
    print(f"{'='*70}")
    
    struct = load_structure("1YWT")
    print(f"\n1. STRUCTURE INFO")
    print(f"   Total atoms: {len(struct)}")
    print(f"   Chains: {np.unique(struct.chain_id)}")
    
    print(f"\n2. CHAIN ASSIGNMENTS")
    print(f"   Binder: Chain A (14-3-3 protein)")
    print(f"   Peptide: Chain C (Phosphorylated Raf-1)")
    
    # Extract peptide sequence
    peptide_seq, peptide_residues = extract_chain_sequence(struct, "C")
    
    print(f"\n3. PEPTIDE ANALYSIS (Chain C)")
    print(f"   Expected: {ref_data['expected_peptide_seq']} ({ref_data['expected_peptide_length']} aa)")
    print(f"   Observed: {peptide_seq} ({len(peptide_residues)} residues)")
    print(f"   Residues: {peptide_residues}")
    
    # Check for SEP
    has_sep = "SEP" in peptide_residues
    print(f"   Has SEP (phosphoserine): {'YES' if has_sep else 'NO'}")
    
    # Compare
    expected = ref_data['expected_peptide_seq']
    missing = []
    for i, aa in enumerate(expected):
        if i >= len(peptide_seq) or peptide_seq[i] != aa:
            missing.append((i+1, aa))
    
    print(f"\n4. DISCREPANCY")
    if missing:
        print(f"   MISSING: {len(missing)} residues")
        for pos, aa in missing:
            print(f"     Position {pos}: {aa}")
        print(f"\n   NOTE: PDB file has partial sequence only!")
        print(f"   Use expected sequence ({expected}) for design work")
    else:
        print(f"   NO DISCREPANCY")
    
    return {
        "pdb_id": "1YWT",
        "expected": expected,
        "observed": peptide_seq,
        "missing": missing,
        "complete": len(missing) == 0,
        "has_sep": has_sep
    }


def print_summary(results):
    """Print comprehensive summary."""
    print(f"\n\n{'='*70}")
    print(f"COMPREHENSIVE SUMMARY")
    print(f"{'='*70}")
    
    print(f"\n{'PDB':<8} {'Expected':<15} {'Observed':<15} {'Missing':<8} {'Status'}")
    print(f"{'-'*8} {'-'*15} {'-'*15} {'-'*8} {'-'*25}")
    
    for r in results:
        exp = r['expected']
        obs = r['observed'] if r['observed'] else "(empty)"
        missing = len(r['missing'])
        status = "COMPLETE" if r['complete'] else f"INCOMPLETE ({missing} missing)"
        print(f"{r['pdb_id']:<8} {exp:<15} {obs:<15} {missing:<8} {status}")
    
    print(f"\n\n{'='*70}")
    print(f"ROLE OF DATA SOURCES")
    print(f"{'='*70}")
    print(f"""
PDB (Protein Data Bank):
  WHAT: 3D atomic coordinates (x, y, z positions)
  WHY:  Shows where atoms are in space
  LIMIT: May have missing residues, water molecules
  USE:  Structural input for AI design

UniProt:
  WHAT: Canonical protein sequences, annotations
  WHY:  Authoritative sequence information
  LIMIT: No 3D coordinates
  USE:  Cross-reference to verify expected sequences

Literature:
  WHAT: Experimental binding affinities, functional data
  WHY:  Published research findings
  LIMIT: May vary between studies
  USE:  Validation baseline for computational predictions

KEY INSIGHT:
  PDB = WHERE (structure)
  UniProt = WHAT (sequence/identity)
  Literature = FUNCTION (affinity/activity)
  
  All three must be cross-referenced for validation!
""")
    
    print(f"{'='*70}")
    print(f"RECOMMENDATIONS")
    print(f"{'='*70}")
    print(f"""
For downstream AI design work:

1. SEQUENCES: Use EXPECTED sequences (from literature/PDB annotation)
   - 1YCR: ETFSDLWKLLPEN (complete in PDB)
   - 1KL5: WSHPQFEK (PDB has only HPQFEK)
   - 1YWT: RLSYpSTP (PDB has only SHSYPA)

2. STRUCTURES: Use PDB coordinates (for 3D structure)
   - All coordinates are experimentally determined
   - Center of mass calculated from observed atoms

3. VALIDATION: Document discrepancies
   - Compare predicted binding to experimental affinities
   - Note which residues were missing in PDB
""")


def main():
    """Main analysis function."""
    print("AIPDx Step 1: Comprehensive Sequence Discrepancy Analysis")
    print("=" * 70)
    
    results = []
    
    # Analyze each complex
    results.append(analyze_1YCR(REFERENCE_DATA["1YCR"]))
    results.append(analyze_1KL5(REFERENCE_DATA["1KL5"]))
    results.append(analyze_1YWT(REFERENCE_DATA["1YWT"]))
    
    # Print summary
    print_summary(results)
    
    # Save results
    output_path = Path("outputs/discrepancy_analysis.json")
    with open(output_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Results saved to: {output_path}")


if __name__ == "__main__":
    main()
