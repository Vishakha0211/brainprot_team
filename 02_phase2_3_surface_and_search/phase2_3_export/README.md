# Phase 4 inputs: output of Phases 2 and 3

Target: 1YCR_A (1YCR peptide, chain A). Binders: 9 AlphaFold scaffolds.
All files come from the same Docker image (pablogainza/masif:latest) and the same settings, so descriptors are comparable.
Patch radius is 12 A and all five features are on (feature mask 1,1,1,1,1). masif_opts.py was not modified.

## Naming

- IDs are kept as the pipeline wrote them. The target is `1YCR_A`.
- A binder ID is the gene name plus the UniProt accession with no punctuation, followed by the chain, for example `MDM4O15151_A`.
- `id_map.csv` links every binder ID to its protein, UniProt accession, source file and vertex count.
- Every chain is `A`, matching the chain inside the PDB files.
- All files keep the `p1_` prefix, including those of the binders.

## Folders

- `data_preparation/01-benchmark_pdbs/<ID>.pdb`: protonated chain used to build the surface (hydrogens added; heavy-atom coordinates unchanged).
- `data_preparation/01-benchmark_surfaces/<ID>.ply`: surface with per-vertex charge, hbond, hphob, iface and normals.
- `data_preparation/descriptors/<ID>/`: descriptors, one row per surface vertex, 80 columns.
- `data_preparation/04b-precomputation_12A/precomputation/<ID>/`: only the light files (p1_X, p1_Y, p1_Z, p1_iface_labels). The large ones (p1_input_feat, p1_list_indices, p1_mask, p1_rho_wrt_center, p1_theta_wrt_center) are left out.
- `source_pdbs/`: the original AlphaFold files of the binders. Coordinates in `shortlist.csv` and `search_results_1YCR_A.csv` are in this frame.
- `phase1_predicted/`: the Phase 1 predicted peptide, the frame of the target coordinates.
- `reference/`: the experimental complex, for checking an alignment (1YCR_real.pdb).

## Descriptors and inversion: do not flip twice

- Target: `descriptors/1YCR_A/p1_desc_flipped.npy` is already inverted. Use it as it is.
- Inversion is MaSIF's own flip, applied to the input features before the network runs: all five features are negated except hydropathy, and the patch angles are mirrored.
- So no column of the 80-dimensional descriptor is left unflipped, and none is flipped afterwards. Do not multiply this file by -1.
- `descriptors/1YCR_A/p1_desc_straight.npy` is the target without inversion. It is included for reference only.
- Binders: `descriptors/<ID>/p1_desc_straight.npy` is not inverted. Use it as it is. Binder flipped files are not exported.

## Shortlist

- `shortlist.csv`, best first: `binder_id,descriptor_distance,vertex_index,target_vertex,source_file`.
- descriptor_distance is the smallest Euclidean distance between the inverted target descriptor of any target vertex and the straight descriptor of any binder vertex. Smaller is better.
- vertex_index is the binder vertex of that best pair. It indexes the rows of the binder's descriptor file and the vertices of its .ply file.
- target_vertex is the target vertex of the same pair. For a peptide without a modified residue every target vertex is searched.
- `search_results_1YCR_A.csv` is the original file, with the x, y, z coordinates of both vertices.
- `shortlist_patches.csv`: the 1500 closest vertex pairs over the whole library, best first, with the same columns as `shortlist.csv`. A binder can appear many times, neighbouring vertices of one region are near duplicates, and a few binders can fill much of the list. These pairs are the starting points for alignment.
- `search_pairs_1YCR_A.csv`: the same pairs with the x, y, z coordinates of both vertices.
- Known binder MDM2: rank 5 of 9, distance 1.092. Ranking by the closest single vertex pair is a weak score: check where the pair lies on the binder.
- Library: 9 binders. Not in the library (failed to build): p300, CBP.

## Caveats

- Scaffolds are full-length AlphaFold models used without trimming. Disordered, low-confidence regions add surface vertices. The confidence of each residue (pLDDT) is in the B-factor column of the files in `source_pdbs/`.
- `p1_sc_labels.npy` is not produced. It is not created for a single peptide in this pipeline.
- The pretrained network was trained on protein-protein interfaces and never saw phosphate patches.

## Phosphorylated residues

This export contains no phosphorylated residue, so none of the following affects it. It applies to peptides with SEP (for example 1YWT) when the same pipeline is run on them.

- Stock `reduce`, `pdb2pqr` and the MaSIF scripts silently drop non-standard residues such as phosphoserine, so these settings were changed.
- A reduce dictionary entry for SEP, and HETATM records converted to ATOM.
- The missing backbone N-H hydrogen of SEP is placed geometrically.
- SEP was added to MaSIF's polar hydrogen, acceptor angle and hydropathy tables. SEP hydropathy is -3.5, an assumption not yet confirmed.
- For pdb2pqr, SEP is treated as SER and the phosphate is added back, with a total phosphate charge of -2. This charge is also an assumption not yet confirmed.
