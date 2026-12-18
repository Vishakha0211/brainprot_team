import os
import re
import requests

import biotite.structure.io.pdbx as pdbx
import biotite.structure.io.pdb as pdb

from esm.sdk.forge import SequenceStructureForgeInferenceClient
from esm.sdk.api import FoldingConfig
from esm.utils.structure.input_builder import (
    ProteinInput,
    StructurePredictionInput,
)
from esm.models.esmfold2.types import Modification


# Keep this version's output separate so it does not overwrite your old files.
OUTPUT_ROOT = "data_ptm_generalized"

PEPTIDE_TAGS = [
    "peptide",
    "phosphopeptide",
    "synthetic peptide",
    "peptide ligand",
    "peptide substrate",
    "peptide inhibitor",
    "strep-tag",
    "strep tag",
]

# Human-readable labels for common CCD component IDs.
# Unknown codes will still be detected and retained by their CCD ID.
MODIFICATION_NAMES = {
    "SEP": "Phosphoserine",
    "TPO": "Phosphothreonine",
    "PTR": "Phosphotyrosine",
    "HYP": "Hydroxyproline",
    "MSE": "Selenomethionine",
}


def get_entities(pdb_id):
    pdb_id = pdb_id.upper()
    entry_url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
    response = requests.get(entry_url, timeout=30)
    response.raise_for_status()
    entry_data = response.json()

    entity_ids = entry_data["rcsb_entry_container_identifiers"]["polymer_entity_ids"]
    entities = {}

    for entity_id in entity_ids:
        entity_url = (
            "https://data.rcsb.org/rest/v1/core/polymer_entity/"
            f"{pdb_id}/{entity_id}"
        )
        response = requests.get(entity_url, timeout=30)
        response.raise_for_status()
        data = response.json()

        description = data.get("rcsb_polymer_entity", {}).get(
            "pdbx_description", "Unknown"
        )
        if isinstance(description, list):
            description = "; ".join(description)

        identifiers = data.get("rcsb_polymer_entity_container_identifiers", {})
        chains = identifiers.get("auth_asym_ids", [])
        polymer_type = data.get("entity_poly", {}).get(
            "rcsb_entity_polymer_type", "Unknown"
        )

        sequence = data.get("entity_poly", {}).get(
            "pdbx_seq_one_letter_code_can", ""
        )
        sequence = "".join(sequence.split()).upper()

        reference_ids = identifiers.get("reference_sequence_identifiers", [])
        uniprot_ids = []
        for reference in reference_ids:
            if reference.get("database_name") == "UniProt":
                accession = reference.get("database_accession")
                if accession and accession not in uniprot_ids:
                    uniprot_ids.append(accession)

        entities[entity_id] = {
            "description": description,
            "chains": chains,
            "polymer_type": polymer_type,
            "sequence": sequence,
            "sequence_length": len(sequence),
            "uniprot_ids": uniprot_ids,
        }

    return entities


def has_peptide_tag(description):
    description = description.lower()
    return any(tag in description for tag in PEPTIDE_TAGS)


def assign_roles(entities):
    peptide_entities = [
        entity_id
        for entity_id, entity in entities.items()
        if has_peptide_tag(entity["description"])
    ]

    if peptide_entities:
        method = "RCSB description/tag"
        binder_entities = [
            entity_id
            for entity_id, entity in entities.items()
            if entity_id not in peptide_entities
            and entity["polymer_type"] == "Protein"
        ]
    else:
        method = "sequence length"
        sorted_entities = sorted(
            entities.items(), key=lambda item: item[1]["sequence_length"]
        )
        peptide_count = len(sorted_entities) // 2
        peptide_entities = [
            entity_id for entity_id, _ in sorted_entities[:peptide_count]
        ]
        binder_entities = [
            entity_id for entity_id, _ in sorted_entities[peptide_count:]
        ]

    return peptide_entities, binder_entities, method


def select_representative_pair(entities, peptide_entities, binder_entities):
    if not peptide_entities:
        raise ValueError("No peptide entity found")
    if not binder_entities:
        raise ValueError("No binder entity found")

    peptide_entity_id = peptide_entities[0]
    binder_entity_id = binder_entities[0]
    peptide_chains = entities[peptide_entity_id]["chains"]
    binder_chains = entities[binder_entity_id]["chains"]

    if not peptide_chains:
        raise ValueError("No peptide chains found")
    if not binder_chains:
        raise ValueError("No binder chains found")

    return (
        peptide_entity_id,
        peptide_chains[0],
        binder_entity_id,
        binder_chains[0],
    )


def parse_modified_sequence(canonical_sequence, modified_sequence, pdb_id, entity_id):
    """Parse RCSB's modified sequence and report all parenthesized CCD components."""
    canonical_sequence = "".join(canonical_sequence.split()).upper()
    compact_modified_sequence = "".join(modified_sequence.split()).upper()

    # Match either a parenthesized component ID such as (SEP), or one letter.
    pattern = re.compile(r"\(([A-Z0-9]+)\)|([A-Z])")
    matches = list(pattern.finditer(compact_modified_sequence))
    covered_sequence = "".join(match.group(0) for match in matches)

    # Do not silently skip punctuation or sequence symbols that this parser cannot read.
    if covered_sequence != compact_modified_sequence:
        raise ValueError(
            f"Could not parse all characters in modified sequence for "
            f"PDB {pdb_id}, entity {entity_id}. Sequence: "
            f"{compact_modified_sequence}"
        )

    residue_tokens = []
    modified_positions = []

    for match in matches:
        component_code = match.group(1)
        normal_residue = match.group(2)

        if component_code:
            residue_tokens.append(component_code)
            modified_positions.append((len(residue_tokens), component_code))
        else:
            residue_tokens.append(normal_residue)

    if len(residue_tokens) != len(canonical_sequence):
        raise ValueError(
            f"Sequence parsing mismatch for PDB {pdb_id}, entity {entity_id}: "
            f"parsed {len(residue_tokens)} residues but canonical sequence has "
            f"{len(canonical_sequence)}"
        )

    ptms = []
    for position, component_code in modified_positions:
        parent_residue = canonical_sequence[position - 1]
        ptms.append(
            {
                "position": position,  # 1-based position in the input sequence
                "residue": parent_residue,
                "modified_residue": component_code,
                "modification": MODIFICATION_NAMES.get(
                    component_code,
                    f"Modified/non-standard component ({component_code})",
                ),
            }
        )

    return ptms, residue_tokens


def get_sequence_and_ptm(pdb_id, entity_id):
    pdb_id = pdb_id.upper()
    url = (
        "https://data.rcsb.org/rest/v1/core/polymer_entity/"
        f"{pdb_id}/{entity_id}"
    )
    response = requests.get(url, timeout=30)
    response.raise_for_status()
    data = response.json()
    entity_poly = data["entity_poly"]

    canonical_sequence = "".join(
        entity_poly.get("pdbx_seq_one_letter_code_can", "").split()
    ).upper()
    modified_sequence = entity_poly.get("pdbx_seq_one_letter_code") or canonical_sequence
    modified_sequence = "".join(modified_sequence.split()).upper()

    ptms, _ = parse_modified_sequence(
        canonical_sequence, modified_sequence, pdb_id, entity_id
    )
    return canonical_sequence, modified_sequence, ptms


def download_and_separate_rcsb_structure(pdb_id, peptide_chain, binder_chain):
    pdb_id = pdb_id.upper()
    download_url = f"https://files.rcsb.org/download/{pdb_id}.pdb"

    print("\nDOWNLOADING RCSB EXPERIMENTAL STRUCTURE")
    print("=" * 70)
    print(f"Downloading: {pdb_id}.pdb")

    response = requests.get(download_url, timeout=120)
    response.raise_for_status()

    output_dir = os.path.join(OUTPUT_ROOT, "experimental")
    os.makedirs(output_dir, exist_ok=True)

    complex_file = os.path.join(output_dir, f"{pdb_id}_complex.pdb")
    peptide_file = os.path.join(output_dir, f"{pdb_id}_peptide.pdb")
    binder_file = os.path.join(output_dir, f"{pdb_id}_binder.pdb")

    with open(complex_file, "wb") as file:
        file.write(response.content)
    print(f"Saved experimental complex: {complex_file}")

    pdb_file = pdb.PDBFile.read(complex_file)
    structure = pdb.get_structure(pdb_file, model=1)

    peptide_structure = structure[structure.chain_id == peptide_chain]
    if peptide_structure.array_length() == 0:
        raise ValueError(f"Peptide chain {peptide_chain} not found in {pdb_id}")

    peptide_output = pdb.PDBFile()
    peptide_output.set_structure(peptide_structure)
    peptide_output.write(peptide_file)
    print(f"Saved experimental peptide: {peptide_file}")

    binder_structure = structure[structure.chain_id == binder_chain]
    if binder_structure.array_length() == 0:
        raise ValueError(f"Binder chain {binder_chain} not found in {pdb_id}")

    binder_output = pdb.PDBFile()
    binder_output.set_structure(binder_structure)
    binder_output.write(binder_file)
    print(f"Saved experimental binder: {binder_file}")

    return complex_file, peptide_file, binder_file


def run_esmfold2(sequence, ptms, output_prefix):
    # ESMFold2 prediction logic intentionally kept as in the current script.
    api_key = os.environ.get("ESM_API_KEY")
    if not api_key:
        raise ValueError("ESM_API_KEY environment variable is not set.")

    client = SequenceStructureForgeInferenceClient(
        model="esmfold2-fast-2026-05",
        url="https://biohub.ai",
        token=api_key,
    )

    modifications = None
    if ptms:
        modifications = [
            Modification(
                position=ptm["position"] - 1,
                ccd=ptm["modified_residue"],
            )
            for ptm in ptms
        ]

    protein = ProteinInput(
        id="A",
        sequence=sequence,
        modifications=modifications,
    )
    fold_input = StructurePredictionInput(sequences=[protein])
    config = FoldingConfig(num_loops=20, num_sampling_steps=100)

    print("Sending sequence to ESMFold2...")
    result = client.fold_all_atom(fold_input, config=config)

    cif_output = f"{output_prefix}.cif"
    pdb_output = f"{output_prefix}.pdb"
    output_dir = os.path.dirname(cif_output)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    with open(cif_output, "w", encoding="utf-8") as file:
        file.write(result.complex.to_mmcif())
    print(f"Saved predicted mmCIF: {cif_output}")

    cif = pdbx.CIFFile.read(cif_output)
    structure = pdbx.get_structure(cif)
    pdb_file = pdb.PDBFile()
    pdb_file.set_structure(structure)
    pdb_file.write(pdb_output)
    print(f"Saved predicted PDB: {pdb_output}")



def download_alphafold_binder(pdb_id, uniprot_id):
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"

    print(f"\nQuerying AlphaFold DB for UniProt: {uniprot_id}")
    print("=" * 70)

    response = requests.get(api_url, timeout=30)
    response.raise_for_status()
    predictions = response.json()

    # The API may return a list of predictions or a single prediction object.
    if isinstance(predictions, dict):
        predictions = [predictions]

    if not isinstance(predictions, list):
        raise ValueError("Unexpected AlphaFold DB API response.")

    # Keep every entry that has a usable PDB download URL.
    valid_predictions = [
        prediction
        for prediction in predictions
        if isinstance(prediction, dict)
        and prediction.get("pdbUrl")
    ]

    if not valid_predictions:
        raise ValueError(
            f"No downloadable AlphaFold structures found for {uniprot_id}"
        )

    output_dir = os.path.join(OUTPUT_ROOT, "predicted")
    os.makedirs(output_dir, exist_ok=True)

    downloaded_files = []

    # Download every returned structure and number them sequentially.
    for index, prediction in enumerate(valid_predictions, start=1):
        pdb_url = prediction["pdbUrl"]

        alphafold_id = (
            prediction.get("modelEntityId")
            or prediction.get("entryId")
            or f"Structure {index}"
        )

        output_file = os.path.join(
            output_dir,
            f"{pdb_id}binder_alphafold{index}.pdb"
        )

        print(f"\nStructure {index}/{len(valid_predictions)}")
        print(f"AlphaFold entry: {alphafold_id}")
        print(f"Downloading: {pdb_url}")

        pdb_response = requests.get(pdb_url, timeout=120)
        pdb_response.raise_for_status()

        with open(output_file, "wb") as file:
            file.write(pdb_response.content)

        downloaded_files.append(output_file)
        print(f"Saved: {output_file}")

    print(f"\nCompleted: downloaded {len(downloaded_files)} structures.")

    return downloaded_files



def analyze_pdb(pdb_id):
    entities = get_entities(pdb_id)
    print(f"\nPDB: {pdb_id}")
    print("=" * 70)

    for entity_id, entity in entities.items():
        print(f"Entity {entity_id}")
        print(f"  Description     : {entity['description']}")
        print(f"  Chains          : {entity['chains']}")
        print(f"  Polymer type    : {entity['polymer_type']}")
        print(f"  Sequence length : {entity['sequence_length']}")
        print(f"  UniProt IDs     : {entity.get('uniprot_ids', [])}")
        print()

    peptide_entities, binder_entities, method = assign_roles(entities)
    print("ROLE ASSIGNMENT")
    print("=" * 70)
    print(f"Method used: {method}")

    print("\nPEPTIDE ENTITIES:")
    for entity_id in peptide_entities:
        entity = entities[entity_id]
        print(
            f"  Entity {entity_id}: {entity['description']} | "
            f"Chains: {entity['chains']} | Length: {entity['sequence_length']}"
        )

    print("\nBINDER ENTITIES:")
    for entity_id in binder_entities:
        entity = entities[entity_id]
        print(
            f"  Entity {entity_id}: {entity['description']} | "
            f"Chains: {entity['chains']} | Length: {entity['sequence_length']}"
        )

    (
        peptide_entity,
        peptide_chain,
        binder_entity,
        binder_chain,
    ) = select_representative_pair(entities, peptide_entities, binder_entities)

    print("\nREPRESENTATIVE PAIR")
    print("=" * 70)
    print(f"Peptide entity : {peptide_entity}")
    print(f"Peptide chain  : {peptide_chain}")
    print(f"Binder entity  : {binder_entity}")
    print(f"Binder chain   : {binder_chain}")

    peptide_sequence, peptide_modified, peptide_ptms = get_sequence_and_ptm(
        pdb_id, peptide_entity
    )
    binder_sequence, binder_modified, binder_ptms = get_sequence_and_ptm(
        pdb_id, binder_entity
    )

    print("\nCOMPLETE SEQUENCES")
    print("=" * 70)
    print(f"Peptide sequence: {peptide_sequence}")
    print(f"Binder sequence : {binder_sequence}")

    print("\nPEPTIDE MODIFIED/NON-STANDARD COMPONENTS")
    print("=" * 70)
    if not peptide_ptms:
        print("None detected")
    else:
        for component in peptide_ptms:
            print(
                f"Position {component['position']}: "
                f"{component['modified_residue']} "
                f"({component['modification']}); "
                f"parent residue={component['residue']}"
            )

    print("\nBINDER MODIFIED/NON-STANDARD COMPONENTS")
    print("=" * 70)
    if not binder_ptms:
        print("None detected")
    else:
        for component in binder_ptms:
            print(
                f"Position {component['position']}: "
                f"{component['modified_residue']} "
                f"({component['modification']}); "
                f"parent residue={component['residue']}"
            )

    binder_uniprot_ids = entities[binder_entity].get("uniprot_ids", [])
    print("\nBINDER UNIPROT")
    print("=" * 70)
    if not binder_uniprot_ids:
        raise ValueError(f"No UniProt mapping found for binder entity {binder_entity}")
    print(f"UniProt IDs: {', '.join(binder_uniprot_ids)}")
    binder_uniprot_id = binder_uniprot_ids[0]
    print(f"Selected UniProt ID: {binder_uniprot_id}")

    print("\nRUNNING PEPTIDE ESMFOLD2 + ALPHAFOLD BINDER")
    print("=" * 70)
    peptide_output = os.path.join(
        OUTPUT_ROOT, "predicted", f"{pdb_id}_peptide_predicted"
    )
    run_esmfold2(peptide_sequence, peptide_ptms, peptide_output)

    download_and_separate_rcsb_structure(pdb_id, peptide_chain, binder_chain)
    download_alphafold_binder(pdb_id, binder_uniprot_id)


if _name_ == "_main_":
    analyze_pdb("1YCR")
    analyze_pdb("1YWT")
