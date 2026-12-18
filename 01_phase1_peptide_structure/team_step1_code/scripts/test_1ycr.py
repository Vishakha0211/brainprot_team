import biotite.structure.io as strucio
import numpy as np

# Load the 1YCR structure
structure = strucio.load_structure("data/raw/1ycr.cif")

# Basic information
print("Total atoms:", len(structure))
print("Chains:", np.unique(structure.chain_id))

# Inspect each chain
for chain in np.unique(structure.chain_id):

    chain_structure = structure[structure.chain_id == chain]

    print("\n-------------------------")
    print("Chain:", chain)
    print("Number of atoms:", len(chain_structure))

    print("Residues:")
    print(np.unique(chain_structure.res_name))