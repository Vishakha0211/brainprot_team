# AIPDx Step 1: Benchmarking Comparison & Protocol Optimization

## Documentation

---

## 1. Purpose of Step 1

**Why are we doing this?**

The AIPDx project aims to design novel peptide binders using AI. Before building the AI system, we need to **validate our computational pipeline against known experimental data**.

**Step 1 Goal:**
> Take three well-documented peptide-binder complexes → download their experimentally determined 3D structures → process them into clean, usable formats → record experimental binding affinities as a baseline for future comparison.

This ensures our computational methods can reproduce what has already been proven in the lab.

---

## 2. The Three Benchmark Complexes

| PDB ID | Target Peptide | Binder | Key Point | Experimental Affinity |
|--------|----------------|--------|-----------|----------------------|
| 1YCR | ETFSDLWKLLPEN | MDM2 | Chain A = MDM2, Chain B = p53 peptide | 600 nM |
| 1KL5 | WSHPQFEK | Strep-Tactin | Strep-tag II benchmark | Not available |
| 1YWT | RLSYpSTP | 14-3-3 | Phosphorylated serine (SEP) must be preserved | 100 nM |

### What These Complexes Represent

- **1YCR**: p53 tumor suppressor peptide bound to MDM2 (cancer research)
- **1KL5**: Strep-tag II peptide bound to Strep-Tactin (protein purification tool)
- **1YWT**: Phosphorylated Raf-1 peptide bound to 14-3-3 (cell signaling)

---

## 3. Biological Concepts (What You Need to Know)

| Term | What It Means | Example in Our Data |
|------|---------------|---------------------|
| **Protein** | Large biological molecule made from amino acid chain | MDM2, 14-3-3 |
| **Peptide** | Short chain of amino acids | ETFSDLWKLLPEN |
| **Binder** | Molecule that binds to the target peptide | MDM2, Strep-Tactin |
| **Complex** | Experimentally observed structure with peptide + binder | 1YCR structure |
| **Residue** | One amino-acid unit within a peptide/protein | S = serine |
| **Atom** | Individual chemical atom with 3D coordinates | Each point in PDB file |
| **PTM** | Post-translational modification (chemical change after protein is made) | Phosphorylation |
| **Phosphorylation** | Addition of phosphate group to a residue | RLSY**p**STP (phosphorylated serine) |
| **SEP** | Structural file representation of phosphorylated serine | Found in 1YWT peptide |
| **Chain** | Distinct molecular chain within a structure | Chain A = binder, Chain B = peptide |
| **PDB ID** | Unique identifier for 3D structures in Protein Data Bank | 1YCR, 1KL5, 1YWT |
| **UniProt ID** | Unique identifier for protein sequences | Q00987 (MDM2) |

---

## 4. What We Built

### 4.1 Project Structure

```
Code/
├── .venv/                          # Python virtual environment
├── data/
│   ├── raw/                        # Downloaded CIF structure files
│   │   ├── 1ycr.cif               # 1YCR complex (818 atoms)
│   │   ├── 1kl5.cif               # 1KL5 complex (3957 atoms)
│   │   └── 1ywt.cif               # 1YWT complex (3708 atoms)
│   └── processed/                  # Isolated peptide/binder PDB files
│       ├── 1ycr_peptide.pdb       # p53 peptide (113 atoms)
│       ├── 1ycr_binder.pdb        # MDM2 protein (705 atoms)
│       ├── 1kl5_peptide.pdb       # Strep-tag II peptide (44 atoms)
│       ├── 1kl5_binder.pdb        # Strep-Tactin (948 atoms)
│       ├── 1ywt_peptide.pdb       # Phosphorylated Raf-1 peptide (50 atoms)
│       └── 1ywt_binder.pdb        # 14-3-3 protein (1793 atoms)
├── outputs/
│   ├── affinity_registry.txt      # Human-readable experimental data
│   └── benchmark_results.json     # Machine-readable results
├── step1.py                       # Main processing script
└── requirements.txt               # Python dependencies
```

### 4.2 Technologies Used

| Technology | Purpose |
|------------|---------|
| **Python** | Programming language |
| **Biotite** | Structural biology library (C-accelerated, NumPy-based) |
| **NumPy** | Array operations and Boolean masking |
| **Requests** | HTTP requests to download structures and fetch UniProt data |

---

## 5. The Processing Pipeline

### Step-by-Step Flow

```
┌─────────────────────────────────────────────────────────────────┐
│  1. FETCH STRUCTURES                                            │
│     Download CIF files from RCSB PDB for 1YCR, 1KL5, 1YWT     │
└─────────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────────┐
│  2. LOAD STRUCTURES                                             │
│     Parse CIF files into Biotite AtomArray objects              │
│     (NumPy-based representation of atoms + annotations)        │
└─────────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────────┐
│  3. INSPECT CHAINS                                              │
│     Identify all chains in each structure                       │
│     Print chain IDs, atom counts, and residue names             │
└─────────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────────┐
│  4. ISOLATE COMPONENTS (Boolean Masking)                        │
│     Extract peptide chain as separate AtomArray                 │
│     Extract binder chain as separate AtomArray                  │
└─────────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────────┐
│  5. VERIFY PTM                                                  │
│     For 1YWT: Confirm phosphorylated serine (SEP) is preserved  │
└─────────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────────┐
│  6. CALCULATE CENTER OF MASS                                     │
│     Compute X, Y, Z coordinates of peptide's center point       │
│     (coordinate reference for binding region)                   │
└─────────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────────┐
│  7. FETCH UNIPROT METADATA                                       │
│     Query UniProt REST API for binder protein information       │
│     Get: protein name, gene, organism, sequence length          │
└─────────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────────┐
│  8. EXPORT CLEAN PDB FILES                                       │
│     Save isolated peptide and binder as separate PDB files      │
│     (input for downstream structural design tools)              │
└─────────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────────┐
│  9. CREATE AFFINITY REGISTRY                                     │
│     Record: PDB ID, peptide, binder, PTM, affinity, source      │
│     Include UniProt metadata for all binders                    │
│     Save as both .txt (human) and .json (machine) formats       │
└─────────────────────────────────────────────────────────────────┘
```

---

## 6. Key Code Explained

### 6.1 Boolean Masking (How We Isolate Components)

```python
def isolate_component(atom_array, chain_id):
    """Extract atoms belonging to a specific chain."""
    chain_mask = atom_array.chain_id == chain_id  # True/False for each atom
    return atom_array[chain_mask]  # Return only atoms where True
```

**Example for 1YCR:**
- Input: 818 atoms (entire complex)
- `chain_mask` for chain B: [False, True, False, True, ...] (113 True values)
- Output: 113 atoms (only the peptide)

### 6.2 Center of Mass Calculation

```python
def calculate_center_of_mass(atom_array):
    """Calculate the average position of all atoms."""
    coords = atom_array.coord  # Array of [x, y, z] for each atom
    com = np.average(coords, axis=0)  # Average across all atoms
    return com  # Returns [x_center, y_center, z_center]
```

**Why this matters:** The center of mass establishes the coordinate reference for the binding pocket location.

### 6.3 UniProt Metadata Fetching

```python
def fetch_uniprot_metadata(uniprot_id):
    """Fetch protein data from UniProt REST API."""
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
    response = requests.get(url)
    data = response.json()
    
    return {
        "uniprot_id": uniprot_id,
        "protein_name": data["proteinDescription"]["recommendedName"]["fullName"]["value"],
        "gene_name": data["genes"][0]["geneName"]["value"],
        "organism": data["organism"]["scientificName"],
        "sequence_length": data["sequence"]["length"]
    }
```

---

## 7. Outputs Generated

### 7.1 Processed PDB Files (data/processed/)

| File | Description | Atoms | Use Case |
|------|-------------|-------|----------|
| 1ycr_peptide.pdb | p53 peptide | 113 | Target for MDM2 binding |
| 1ycr_binder.pdb | MDM2 protein | 705 | Binder structure |
| 1kl5_peptide.pdb | Strep-tag II peptide | 44 | Target for Strep-Tactin binding |
| 1kl5_binder.pdb | Strep-Tactin | 948 | Binder structure |
| 1ywt_peptide.pdb | Phosphorylated Raf-1 peptide | 50 | Target for 14-3-3 binding |
| 1ywt_binder.pdb | 14-3-3 protein | 1793 | Binder structure |

### 7.2 Affinity Registry (outputs/affinity_registry.txt)

Contains for each complex:
- PDB ID
- Peptide sequence
- Binder name
- Chain assignments
- PTM information
- Peptide center of mass coordinates
- Experimental binding affinity
- Literature source
- UniProt ID, protein name, gene, organism, sequence length

### 7.3 Machine-Readable Results (outputs/benchmark_results.json)

JSON format containing all metadata for programmatic access in downstream steps.

---

## 8. UniProt Metadata Summary

| Binder | UniProt ID | Protein Name | Gene | Organism | Sequence Length |
|--------|------------|--------------|------|----------|-----------------|
| MDM2 | Q00987 | E3 ubiquitin-protein ligase Mdm2 | MDM2 | Homo sapiens | 491 aa |
| Strep-Tactin | P22629 | Streptavidin | - | Streptomyces avidinii | 183 aa |
| 14-3-3 | Q04917 | 14-3-3 protein eta | YWHAH | Homo sapiens | 246 aa |

---

## 9. How to Reproduce

### Prerequisites
- Python 3.x installed
- Internet connection (for initial download)

### Steps

```bash
# 1. Navigate to project directory
cd Code

# 2. Create virtual environment
py -m venv .venv

# 3. Activate virtual environment
.\.venv\Scripts\activate

# 4. Install dependencies
pip install -r requirements.txt

# 5. Run Step 1 script
python step1.py
```

### What Happens When You Run

1. Downloads 3 CIF files from RCSB PDB (if not already downloaded)
2. Loads structures into Biotite AtomArray objects
3. Inspects and identifies chains
4. Isolates peptide and binder using Boolean masking
5. Verifies PTM preservation for 1YWT
6. Calculates peptide center of mass
7. Fetches UniProt metadata for all binders
8. Saves 6 clean PDB files to data/processed/
9. Creates affinity registry (text and JSON formats)
10. Prints summary of all deliverables

---

## 10. Connection to Final AIPDx System

### Where Step 1 Fits

```
Step 1: Benchmarking (Current)
    ↓
    Extract known peptide-binder structures
    ↓
    Create experimental baseline
    ↓
Step 2+: AI Pipeline (Future)
    ↓
    Generate candidate binders using RFdiffusion
    ↓
    Design sequences with ProteinMPNN
    ↓
    Validate with AlphaFold/ESMFold
    ↓
    Compare against Step 1 experimental data
```

### What Step 1 Provides

1. **Clean structural inputs** for generative AI models
2. **Experimental binding affinities** for validation
3. **Coordinate references** (center of mass) for binding pocket location
4. **UniProt metadata** for protein identification and cross-referencing

---

## 11. Key Takeaways

1. **We successfully processed 3 benchmark complexes** from RCSB PDB
2. **Isolated peptide and binder structures** are ready for downstream use
3. **PTM preserved** for 1YWT (phosphorylated serine as SEP)
4. **Center of mass coordinates** calculated for binding region reference
5. **Experimental affinities recorded** with literature sources
6. **UniProt metadata integrated** for all binders
7. **Reproducible script** created for future use

---

## 12. Troubleshooting

### Common Issues

| Issue | Solution |
|-------|----------|
| `ModuleNotFoundError: No module named 'biotite'` | Run `pip install numpy biotite requests` |
| `ConnectionError: Failed to resolve files.rcsb.org` | Check internet connection |
| `UnicodeEncodeError` | Script uses `[OK]` instead of Unicode checkmarks |
| `FileNotFoundError` | Ensure you're in the `Code/` directory |

### Checking File Sizes

```bash
# Check raw files
ls -la data/raw/

# Check processed files
ls -la data/processed/

# Check outputs
ls -la outputs/
```

---

*Documentation generated for AIPDx Step 1: Benchmarking Comparison & Protocol Optimization*
