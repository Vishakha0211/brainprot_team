import requests
import re
import os
import shutil
import subprocess
from pathlib import Path
from dotenv import load_dotenv
import sys, shlex

load_dotenv()

ALPHAFOLD_BINDER_DIR = Path(os.environ.get("ALPHAFOLD_BINDER_DIR", "data/alphafold_binders"))
MASIF_DOCKER_IMAGE = "pablogainza/masif:latest"
PREDICTED_DIR = Path("data/predicted")
MASIF_OUTPUT_DIR = Path("data/masif")
MASIF_WORKING_DIR = "/masif/data/masif_ppi_search"
MASIF_SOURCE_DIR = "/masif/source"

import biotite.structure.io.pdbx as pdbx
import biotite.structure.io.pdb as pdb

from esm.sdk.forge import SequenceStructureForgeInferenceClient
from esm.sdk.api import FoldingConfig

from esm.utils.structure.input_builder import (
    ProteinInput,
    StructurePredictionInput
)

from esm.models.esmfold2.types import Modification


PEPTIDE_TAGS = [
    "peptide",
    "phosphopeptide",
    "synthetic peptide",
    "peptide ligand",
    "peptide substrate",
    "peptide inhibitor",
    "strep-tag",
    "strep tag"
]

def check_docker():

    print("\nCHECKING DOCKER")
    print("=" * 70)

    try:

        subprocess.run(
            ["docker", "info"],
            check=True,
            capture_output=True,
            text=True
        )

    except FileNotFoundError:

        raise RuntimeError(
            "Docker was not found. "
            "Install Docker Desktop and add Docker to PATH."
        )

    except subprocess.CalledProcessError:

        raise RuntimeError(
            "Docker is installed but the Docker engine "
            "is not running. Start Docker Desktop."
        )

    print("Docker engine is running.")

    image_check = subprocess.run(
        [
            "docker",
            "image",
            "inspect",
            MASIF_DOCKER_IMAGE
        ],
        capture_output=True,
        text=True
    )

    if image_check.returncode != 0:

        print("MaSIF Docker image not found locally.")
        print("Downloading MaSIF Docker image...")

        subprocess.run(
            [
                "docker",
                "pull",
                MASIF_DOCKER_IMAGE
            ],
            check=True
        )

    print("MaSIF Docker image is ready.")



def get_entities(pdb_id):

    pdb_id = pdb_id.upper()

    entry_url = (
        f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
    )

    response = requests.get(entry_url, timeout=30)
    response.raise_for_status()

    entry_data = response.json()

    entity_ids = entry_data[
        "rcsb_entry_container_identifiers"
    ]["polymer_entity_ids"]

    entities = {}

    for entity_id in entity_ids:

        entity_url = (
            f"https://data.rcsb.org/rest/v1/core/polymer_entity/"
            f"{pdb_id}/{entity_id}"
        )

        response = requests.get(entity_url, timeout=30)
        response.raise_for_status()

        data = response.json()

        description = data.get(
            "rcsb_polymer_entity", {}
        ).get("pdbx_description", "Unknown")

        if isinstance(description, list):
            description = "; ".join(description)

        chains = data[
            "rcsb_polymer_entity_container_identifiers"
        ].get("auth_asym_ids", [])

        polymer_type = data.get(
            "entity_poly", {}
        ).get("rcsb_entity_polymer_type", "Unknown")

        sequence = data.get(
            "entity_poly", {}
        ).get("pdbx_seq_one_letter_code_can", "")

        sequence = "".join(sequence.split())

        sequence_length = len(sequence)

        entities[entity_id] = {
            "description": description,
            "chains": chains,
            "polymer_type": polymer_type,
            "sequence": sequence,
            "sequence_length": sequence_length
        }

    return entities


def has_peptide_tag(description):

    description = description.lower()

    for tag in PEPTIDE_TAGS:

        if tag in description:
            return True

    return False


def assign_roles(entities):

    peptide_entities = []

    for entity_id, entity in entities.items():

        if has_peptide_tag(entity["description"]):
            peptide_entities.append(entity_id)

    if len(peptide_entities) > 0:

        method = "RCSB description/tag"

        binder_entities = [
            entity_id
            for entity_id in entities
            if entity_id not in peptide_entities
            and entities[entity_id]["polymer_type"] == "Protein"
        ]

    else:

        method = "sequence length"

        sorted_entities = sorted(
            entities.items(),
            key=lambda x: x[1]["sequence_length"]
        )

        n = len(sorted_entities)

        peptide_count = n // 2

        peptide_entities = [
            entity_id
            for entity_id, entity in sorted_entities[:peptide_count]
        ]

        binder_entities = [
            entity_id
            for entity_id, entity in sorted_entities[peptide_count:]
        ]

    return peptide_entities, binder_entities, method


def select_representative_pair(
    entities,
    peptide_entities,
    binder_entities
):

    if len(peptide_entities) == 0:
        raise ValueError("No peptide entity found")

    if len(binder_entities) == 0:
        raise ValueError("No binder entity found")

    peptide_entity_id = peptide_entities[0]

    binder_entity_id = binder_entities[0]

    peptide_chains = entities[
        peptide_entity_id
    ]["chains"]

    binder_chains = entities[
        binder_entity_id
    ]["chains"]

    if len(peptide_chains) == 0:
        raise ValueError("No peptide chains found")

    if len(binder_chains) == 0:
        raise ValueError("No binder chains found")

    peptide_chain = peptide_chains[0]

    binder_chain = binder_chains[0]

    return (
        peptide_entity_id,
        peptide_chain,
        binder_entity_id,
        binder_chain
    )


def get_sequence_and_ptm(pdb_id, entity_id):

    pdb_id = pdb_id.upper()

    url = (
        f"https://data.rcsb.org/rest/v1/core/polymer_entity/"
        f"{pdb_id}/{entity_id}"
    )

    response = requests.get(url, timeout=30)
    response.raise_for_status()

    data = response.json()

    entity_poly = data["entity_poly"]

    canonical_sequence = entity_poly[
        "pdbx_seq_one_letter_code_can"
    ]

    canonical_sequence = "".join(
        canonical_sequence.split()
    )

    modified_sequence = entity_poly.get(
        "pdbx_seq_one_letter_code",
        ""
    )

    modified_sequence = "".join(
        modified_sequence.split()
    )

    tokens = re.findall(
        r"\(([A-Za-z0-9]+)\)|([A-Za-z])",
        modified_sequence
    )

    residue_tokens = []

    for modified, normal in tokens:

        if modified:
            residue_tokens.append(modified)

        else:
            residue_tokens.append(normal)

    ptms = []

    for position, residue in enumerate(
        residue_tokens,
        start=1
    ):

        if residue == "SEP":

            ptms.append({
                "position": position,
                "residue": "S",
                "modified_residue": "SEP",
                "modification": "Phosphoserine"
            })

    return (
        canonical_sequence,
        modified_sequence,
        ptms
    )


def run_esmfold2(
    sequence,
    ptms,
    output_prefix
):

    api_key = os.environ.get("ESM_API_KEY")

    if not api_key:
        raise ValueError(
            "ESM_API_KEY environment variable is not set."
        )

    client = SequenceStructureForgeInferenceClient(
        model="esmfold2-fast-2026-05",
        url="https://biohub.ai",
        token=api_key
    )

    modifications = None

    if ptms:

        modifications = [
            Modification(
                position=ptm["position"] - 1,
                ccd=ptm["modified_residue"]
            )
            for ptm in ptms
        ]

    protein = ProteinInput(
        id="A",
        sequence=sequence,
        modifications=modifications
    )

    fold_input = StructurePredictionInput(
        sequences=[protein]
    )

    config = FoldingConfig(
        num_loops=20,
        num_sampling_steps=100
    )

    print("Sending sequence to ESMFold2...")

    result = client.fold_all_atom(
        fold_input,
        config=config
    )

    cif_output = f"{output_prefix}.cif"
    pdb_output = f"{output_prefix}.pdb"

    output_dir = os.path.dirname(cif_output)

    if output_dir:
        os.makedirs(
            output_dir,
            exist_ok=True
        )

    with open(cif_output, "w") as file:

        file.write(
            result.complex.to_mmcif()
        )

    print(
        f"Saved predicted mmCIF: {cif_output}"
    )

    cif = pdbx.CIFFile.read(cif_output)

    structure = pdbx.get_structure(cif)

    pdb_file = pdb.PDBFile()

    pdb_file.set_structure(structure)

    pdb_file.write(pdb_output)

    print(
        f"Saved predicted PDB: {pdb_output}"
    )

def get_alphafold_binder_path(pdb_id):
    source_file = ALPHAFOLD_BINDER_DIR / f"{pdb_id.upper()}.pdb"
    if not source_file.is_file():
        raise FileNotFoundError(
            f"AlphaFold PDB not found for {pdb_id}: expected at {source_file}. "
        )
    return source_file

def use_alphafold_binder(pdb_id):
    
    source_file = get_alphafold_binder_path(pdb_id)

    if not os.path.isfile(source_file):
        raise FileNotFoundError(
            f"AlphaFold PDB not found: {source_file}"
        )

    output_dir = "data/predicted"
    os.makedirs(output_dir, exist_ok=True)

    output_file = (
        f"{output_dir}/{pdb_id}_binder_alphafold.pdb"
    )

    shutil.copy2(source_file, output_file)

    print(
        f"Using AlphaFold binder structure: {output_file}"
    )

    return output_file

def analyze_pdb(pdb_id):

    entities = get_entities(pdb_id)

    print(f"\nPDB: {pdb_id}")
    print("=" * 70)

    for entity_id, entity in entities.items():

        print(f"Entity {entity_id}")

        print(
            f"  Description     : "
            f"{entity['description']}"
        )

        print(
            f"  Chains          : "
            f"{entity['chains']}"
        )

        print(
            f"  Polymer type    : "
            f"{entity['polymer_type']}"
        )

        print(
            f"  Sequence length : "
            f"{entity['sequence_length']}"
        )

        print()

    peptide_entities, binder_entities, method = (
        assign_roles(entities)
    )

    print("ROLE ASSIGNMENT")
    print("=" * 70)

    print(
        f"Method used: {method}"
    )

    print("\nPEPTIDE ENTITIES:")

    for entity_id in peptide_entities:

        entity = entities[entity_id]

        print(
            f"  Entity {entity_id}: "
            f"{entity['description']} | "
            f"Chains: {entity['chains']} | "
            f"Length: {entity['sequence_length']}"
        )

    print("\nBINDER ENTITIES:")

    for entity_id in binder_entities:

        entity = entities[entity_id]

        print(
            f"  Entity {entity_id}: "
            f"{entity['description']} | "
            f"Chains: {entity['chains']} | "
            f"Length: {entity['sequence_length']}"
        )

    (
        peptide_entity,
        peptide_chain,
        binder_entity,
        binder_chain
    ) = select_representative_pair(
        entities,
        peptide_entities,
        binder_entities
    )

    print("\nREPRESENTATIVE PAIR")
    print("=" * 70)

    print(
        f"Peptide entity : "
        f"{peptide_entity}"
    )

    print(
        f"Peptide chain  : "
        f"{peptide_chain}"
    )

    print(
        f"Binder entity  : "
        f"{binder_entity}"
    )

    print(
        f"Binder chain   : "
        f"{binder_chain}"
    )

    peptide_sequence, peptide_modified, peptide_ptms = (
        get_sequence_and_ptm(
            pdb_id,
            peptide_entity
        )
    )

    binder_sequence, binder_modified, binder_ptms = (
        get_sequence_and_ptm(
            pdb_id,
            binder_entity
        )
    )

    print("\nCOMPLETE SEQUENCES")
    print("=" * 70)

    print(
        f"Peptide sequence: "
        f"{peptide_sequence}"
    )

    print(
        f"Binder sequence : "
        f"{binder_sequence}"
    )

    print("\nPEPTIDE PTMs")
    print("=" * 70)

    if len(peptide_ptms) == 0:

        print("No PTMs found")

    else:

        for ptm in peptide_ptms:

            print(
                f"Position {ptm['position']}: "
                f"{ptm['modified_residue']} "
                f"({ptm['modification']})"
            )

    print("\nBINDER PTMs")
    print("=" * 70)

    if len(binder_ptms) == 0:

        print("No PTMs found")

    else:

        for ptm in binder_ptms:

            print(
                f"Position {ptm['position']}: "
                f"{ptm['modified_residue']} "
                f"({ptm['modification']})"
            )

    print("\nRUNNING PEPTIDE ESMFOLD2 + ALPHAFOLD BINDER")
    print("=" * 70)

    peptide_output = (
        f"data/predicted/"
        f"{pdb_id}_peptide_predicted"
    )

    run_esmfold2(
        peptide_sequence,
        peptide_ptms,
        peptide_output
    )

    binder_file = use_alphafold_binder(pdb_id)
    peptide_file = f"{peptide_output}.pdb"

    return binder_file, peptide_file

import csv
import json

import numpy as np


STANDARD_RESIDUES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "UNK",
}
PHOSPHO_RESIDUES = {"SEP", "TPO", "PTR"}
PHOSPHATE_ATOMS = {"P", "OP1", "OP2", "OP3", "O1P", "O2P", "O3P"}

SUPPORTED_PTMS = {"SEP"}
SEP_PHOSPHATE_OXYGENS = ["O1P", "O2P", "O3P"]
SEP_REQUIRED_HYDROGENS = ["H", "HA", "HB2", "HB3"]

SEP_PHOSPHATE_CHARGE = -2
SEP_HYDROPATHY = -3.5

EXPECTED_PTMS = {"1YCR": [], "1YWT": ["SEP"]}

AMIDE_N_H_BOND_LENGTH = 1.01
TARGET_FOCUS_RADIUS = 6.0
DESCRIPTOR_SIZE = 80
SCAFFOLD_DIR = Path("data/scaffolds")
MASIF_LIBRARY_DIR = MASIF_OUTPUT_DIR / "library"
MASIF_PARAMS_MODULE = "pipeline_custom_params"

ALPHAFOLD_API_URL = "https://alphafold.ebi.ac.uk/api/prediction"
ALPHAFOLD_FILE_URL = "https://alphafold.ebi.ac.uk/files"
ALPHAFOLD_FILE_VERSIONS = (6, 5, 4)
LARGE_PROTEIN_RESIDUES = 1500

LIBRARY_PROTEINS = [
    ("MDM4", "O15151"),
    ("p300", "Q09472"),
    ("CBP", "Q92793"),
    ("RPA70", "P27694"),
    ("HMGB1", "P09429"),
    ("TFB1", "P32776"),
    ("MUL1", "Q969V5"),
    ("S100A4", "P26447"),
    ("S100B", "P04271"),
    ("TAF9", "Q16594"),
]

CONTROL_PROTEINS = [
    ("MDM2", "Q00987"),
]

KNOWN_BINDERS = {"1YCR": "MDM2"}


def build_reduce_het_dict():

    atoms = [
        ("N", ["CA", "H", "H2"]),
        ("CA", ["N", "CB", "C", "HA"]),
        ("CB", ["CA", "OG", "HB2", "HB3"]),
        ("OG", ["CB", "P"]),
        ("C", ["CA", "O", "OXT"]),
        ("O", ["C"]),
        ("OXT", ["C", "HXT"]),
        ("P", ["OG", "O1P", "O2P", "O3P"]),
        ("O1P", ["P"]),
        ("O2P", ["P"]),
        ("O3P", ["P"]),
        ("H", ["N"]),
        ("H2", ["N"]),
        ("HA", ["CA"]),
        ("HB2", ["CB"]),
        ("HB3", ["CB"]),
        ("HXT", ["OXT"])
    ]

    lines = ["RESIDUE   %-4s%6d" % ("SEP", len(atoms))]

    for atom_name, neighbours in atoms:

        line = "CONECT      %-4s%4d" % (atom_name, len(neighbours))
        line += "".join(" %-4s" % neighbour for neighbour in neighbours)

        lines.append(line.rstrip())

    lines.append("END")

    return "\n".join(lines) + "\n"


def write_text_file(path, text):

    path = Path(path)

    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with open(path, "w", newline="\n") as file:

        file.write(text)


def is_hydrogen_atom(atom_name):

    return atom_name.lstrip("0123456789").startswith("H")


def read_pdb_residues(pdb_file):

    pdb_file = Path(pdb_file)

    if not pdb_file.is_file():

        raise FileNotFoundError(
            f"PDB file not found: {pdb_file}"
        )

    with open(pdb_file, "r") as file:

        lines = file.read().splitlines()

    residues = []
    residue_lookup = {}

    for line_number, line in enumerate(lines):

        if not line.startswith(("ATOM  ", "HETATM")):

            continue

        residue_key = (
            line[21],
            int(line[22:26]),
            line[26]
        )

        if residue_key not in residue_lookup:

            residue_lookup[residue_key] = len(residues)

            residues.append({
                "chain": line[21],
                "res_id": int(line[22:26]),
                "icode": line[26],
                "res_name": line[17:20].strip(),
                "hetero": line.startswith("HETATM"),
                "atoms": {},
                "line_numbers": {},
                "last_line": line_number
            })

        residue = residues[residue_lookup[residue_key]]
        atom_name = line[12:16].strip()

        residue["last_line"] = line_number

        if atom_name in residue["atoms"]:

            continue

        residue["atoms"][atom_name] = np.array([
            float(line[30:38]),
            float(line[38:46]),
            float(line[46:54])
        ])

        residue["line_numbers"][atom_name] = line_number

    return lines, residues


def validate_peptide_structure(peptide_pdb, expected_modified = None):

    print("\nVALIDATING PEPTIDE STRUCTURE (MASIF STEP 1)")
    print("=" * 70)

    lines, residues = read_pdb_residues(peptide_pdb)

    report = {
        "file": str(peptide_pdb),
        "n_atoms": sum(len(residue["atoms"]) for residue in residues),
        "chains": sorted(set(residue["chain"] for residue in residues)),
        "modified": {}
    }

    for residue in residues:

        if residue["res_name"] in STANDARD_RESIDUES:

            continue

        report["modified"].setdefault(residue["res_name"], []).append({
            "chain": residue["chain"],
            "res_id": residue["res_id"],
            "hetero": residue["hetero"],
            "phosphate_atoms": sorted(set(residue["atoms"]) & PHOSPHATE_ATOMS)
        })

    problems = []

    if expected_modified is not None:

        expected = set(expected_modified)

        for name in sorted(expected - set(report["modified"])):

            problems.append(
                f"expected {name} is missing (lost or renamed)"
            )

        for name in sorted(set(report["modified"]) - expected):

            problems.append(
                f"unexpected non-standard residue {name}"
            )

    for name, entries in report["modified"].items():

        if name not in PHOSPHO_RESIDUES:

            continue

        for entry in entries:

            found = entry["phosphate_atoms"]

            if "P" not in found or len(found) < 4:

                problems.append(
                    f"{name} {entry['chain']}{entry['res_id']} has an "
                    f"incomplete phosphate: {found}"
                )

    print(f"Input PDB: {peptide_pdb}")
    print(f"Atoms: {report['n_atoms']}")
    print(f"Chains: {report['chains']}")

    if report["modified"]:

        for name, entries in report["modified"].items():

            for entry in entries:

                print(
                    f"{name} {entry['chain']}{entry['res_id']} | "
                    f"{'HETATM' if entry['hetero'] else 'ATOM'} | "
                    f"phosphate atoms: {entry['phosphate_atoms']}"
                )

    else:

        print("No modified residues")

    if problems:

        raise ValueError(
            f"MaSIF Step 1 failed for {peptide_pdb}: "
            + "; ".join(problems)
        )

    print("Step 1 PASS")

    return report


def place_amide_hydrogen(c_prev, n, ca):

    to_c_prev = (n - c_prev) / np.linalg.norm(n - c_prev)
    to_ca = (n - ca) / np.linalg.norm(n - ca)

    direction = to_c_prev + to_ca
    direction = direction / np.linalg.norm(direction)

    return n + AMIDE_N_H_BOND_LENGTH * direction


def add_missing_amide_hydrogens(protonated_pdb, output_pdb):

    lines, residues = read_pdb_residues(protonated_pdb)

    repaired = []
    insertions = {}

    for residue_number, residue in enumerate(residues):

        is_first = (
            residue_number == 0
            or residues[residue_number - 1]["chain"] != residue["chain"]
        )

        if is_first or residue["res_name"] == "PRO":

            continue

        if "H" in residue["atoms"]:

            continue

        previous = residues[residue_number - 1]

        for atom_name in ("N", "CA"):

            if atom_name not in residue["atoms"]:

                raise ValueError(
                    f"{residue['res_name']} {residue['chain']}{residue['res_id']} "
                    f"has no {atom_name}; cannot place its amide hydrogen"
                )

        if "C" not in previous["atoms"]:

            raise ValueError(
                f"{previous['res_name']} {previous['chain']}{previous['res_id']} "
                f"has no C; cannot place the next amide hydrogen"
            )

        c_prev = previous["atoms"]["C"]
        n = residue["atoms"]["N"]
        ca = residue["atoms"]["CA"]

        if np.linalg.norm(n - c_prev) > 2.0:

            raise ValueError(
                f"Chain break before {residue['res_name']} "
                f"{residue['chain']}{residue['res_id']}: "
                f"C-N distance is {np.linalg.norm(n - c_prev):.2f} A"
            )

        h_position = place_amide_hydrogen(c_prev, n, ca)

        n_line = lines[residue["line_numbers"]["N"]].ljust(78)
        tail = n_line[54:78]
        tail = tail[:22] + " H"

        new_line = (
            n_line[:6]
            + "{:>5}".format(0)
            + " "
            + " H  "
            + n_line[16:30]
            + "{:8.3f}{:8.3f}{:8.3f}".format(*h_position)
            + tail
        )

        insertions[residue["last_line"]] = new_line

        repaired.append({
            "chain": residue["chain"],
            "res_id": residue["res_id"],
            "res_name": residue["res_name"],
            "position": h_position.tolist()
        })

    output_lines = []

    for line_number, line in enumerate(lines):

        output_lines.append(line)

        if line_number in insertions:

            output_lines.append(insertions[line_number])

    serial = 0

    for index, line in enumerate(output_lines):

        if line.startswith(("ATOM  ", "HETATM", "TER   ")):

            serial += 1
            output_lines[index] = line[:6] + "{:>5}".format(serial) + line[11:]

    write_text_file(output_pdb, "\n".join(output_lines) + "\n")

    return repaired


def validate_protonated_structure(protonated_pdb):

    lines, residues = read_pdb_residues(protonated_pdb)

    problems = []

    n_hydrogens = sum(
        1
        for residue in residues
        for atom_name in residue["atoms"]
        if is_hydrogen_atom(atom_name)
    )

    if n_hydrogens == 0:

        problems.append("no hydrogens were added")

    for residue_number, residue in enumerate(residues):

        label = f"{residue['res_name']} {residue['chain']}{residue['res_id']}"

        is_first = (
            residue_number == 0
            or residues[residue_number - 1]["chain"] != residue["chain"]
        )

        if not is_first and residue["res_name"] != "PRO":

            if "H" not in residue["atoms"]:

                problems.append(f"{label} has no amide hydrogen")

        if residue["res_name"] == "SEP":

            for atom_name in SEP_REQUIRED_HYDROGENS:

                if atom_name not in residue["atoms"]:

                    problems.append(f"{label} is missing {atom_name}")

            oxygens = [
                residue["atoms"][atom_name]
                for atom_name in SEP_PHOSPHATE_OXYGENS + ["OG"]
                if atom_name in residue["atoms"]
            ]

            for atom_name, position in residue["atoms"].items():

                if not is_hydrogen_atom(atom_name):

                    continue

                for oxygen in oxygens:

                    if np.linalg.norm(position - oxygen) < 1.3:

                        problems.append(
                            f"{label}: hydrogen {atom_name} sits on an "
                            f"ester/phosphate oxygen (phosphate was protonated)"
                        )

    if problems:

        raise ValueError(
            f"Protonation check failed for {protonated_pdb}: "
            + "; ".join(sorted(set(problems)))
        )

    return {
        "n_hydrogens": n_hydrogens,
        "n_residues": len(residues)
    }


def run_masif_docker(shell_commands, output_dir, step_name):

    output_dir = Path(output_dir).resolve()

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    shell_commands = [
        "set -e",
        f"export PYTHONPATH="
        f"\"${{PYTHONPATH}}:{MASIF_SOURCE_DIR}:{MASIF_WORKING_DIR}"
        f":{MASIF_WORKING_DIR}/data_preparation\""
    ] + shell_commands

    shell_script = " && ".join(shell_commands)

    output_mount = (
        f"type=bind,"
        f"source={output_dir},"
        f"target={MASIF_WORKING_DIR}/data_preparation"
    )

    docker_command = [
        "docker",
        "run",
        "--rm",
        "--mount",
        output_mount,
        "-w",
        MASIF_WORKING_DIR,
        MASIF_DOCKER_IMAGE,
        "bash",
        "-lc",
        shell_script
    ]

    try:

        subprocess.run(
            docker_command,
            check=True
        )

    except subprocess.CalledProcessError as error:

        raise RuntimeError(
            f"{step_name} failed. "
            f"Docker returned exit code {error.returncode}."
        )


def check_expected_files(expected_files, step_name):

    missing_files = [
        file
        for file in expected_files
        if not Path(file).is_file()
    ]

    if missing_files:

        raise RuntimeError(
            f"{step_name} finished, but some expected output "
            "files are missing:\n"
            + "\n".join(map(str, missing_files))
        )


def check_structure_arguments(peptide_pdb, pdb_id, chain_id):

    peptide_pdb = Path(peptide_pdb).resolve()

    if not peptide_pdb.is_file():

        raise FileNotFoundError(
            f"Peptide PDB not found: {peptide_pdb}"
        )

    if not re.fullmatch(r"[A-Za-z0-9]+", pdb_id):

        raise ValueError(
            f"Invalid structure identifier: {pdb_id}"
        )

    if not re.fullmatch(r"[A-Z0-9]", chain_id):

        raise ValueError(
            f"Invalid chain identifier: {chain_id}"
        )

    lines, residues = read_pdb_residues(peptide_pdb)

    available_chains = set(residue["chain"] for residue in residues)

    if chain_id not in available_chains:

        raise ValueError(
            f"Chain {chain_id} not found in {peptide_pdb}. "
            f"Available chains: {available_chains}"
        )

    return peptide_pdb


def masif_protonate(peptide_pdb, pdb_id, output_dir, chain_id = "A"):

    print("\nPROTONATING PEPTIDE (MASIF STEP 2)")
    print("=" * 70)

    peptide_pdb = check_structure_arguments(peptide_pdb, pdb_id, chain_id)

    output_dir = Path(output_dir).resolve()

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    lines, residues = read_pdb_residues(peptide_pdb)

    unsupported = sorted(set(
        residue["res_name"]
        for residue in residues
        if residue["res_name"] in PHOSPHO_RESIDUES - SUPPORTED_PTMS
    ))

    if unsupported:

        raise NotImplementedError(
            f"No reduce/MaSIF parameters yet for {unsupported}. "
            f"Supported modified residues: {sorted(SUPPORTED_PTMS)}"
        )

    clean_lines = []

    for line in lines:

        if line.startswith("HETATM") and line[17:20].strip() in SUPPORTED_PTMS:

            line = "ATOM  " + line[6:]

        clean_lines.append(line)

    write_text_file(
        output_dir / "peptide_input.pdb",
        "\n".join(clean_lines) + "\n"
    )

    write_text_file(
        output_dir / "reduce_het_dict_SEP.txt",
        build_reduce_het_dict()
    )

    trim_command = (
        "(reduce -Trim data_preparation/peptide_input.pdb "
        "> data_preparation/reduce_trimmed.pdb "
        "2> data_preparation/reduce_trim.log || true)"
    )

    add_command = (
        "(reduce -HIS -DB data_preparation/reduce_het_dict_SEP.txt "
        "data_preparation/reduce_trimmed.pdb "
        "> data_preparation/reduce_protonated.pdb "
        "2> data_preparation/reduce_add_h.log || true)"
    )

    print(f"Input PDB: {peptide_pdb}")
    print(f"Output directory: {output_dir}")

    print("\nSTARTING REDUCE")
    print("-" * 70)

    run_masif_docker(
        [trim_command, add_command],
        output_dir,
        "MaSIF Step 2 (reduce)"
    )

    protonated_raw = output_dir / "reduce_protonated.pdb"
    log_file = output_dir / "reduce_add_h.log"

    if not protonated_raw.is_file() or protonated_raw.stat().st_size == 0:

        raise RuntimeError(
            "reduce produced no output. See "
            f"{log_file} and {output_dir / 'reduce_trim.log'}"
        )

    with open(log_file, "r") as file:

        for line in file:

            if "Added" in line or "ERROR" in line or "WARNING" in line:

                print("reduce:", line.strip())

    raw_pdb_file = output_dir / "00-raw_pdbs" / f"{pdb_id}.pdb"

    repaired = add_missing_amide_hydrogens(protonated_raw, raw_pdb_file)

    for entry in repaired:

        print(
            f"Placed missing amide H on {entry['res_name']} "
            f"{entry['chain']}{entry['res_id']} (geometric)"
        )

    summary = validate_protonated_structure(raw_pdb_file)

    print("\nPEPTIDE PROTONATED SUCCESFULLY")
    print("=" * 70)
    print(f"Hydrogens: {summary['n_hydrogens']}")
    print(f"Repaired amide hydrogens: {len(repaired)}")
    print(f"Protonated PDB: {raw_pdb_file}")

    return {
        "protonated_pdb": str(raw_pdb_file),
        "repaired_residues": [
            f"{entry['res_name']}{entry['chain']}{entry['res_id']}"
            for entry in repaired
        ],
        "n_hydrogens": summary["n_hydrogens"]
    }


SURFACE_SCRIPT = '''
import json
import os
import shutil
import sys
import tempfile
from subprocess import Popen, PIPE

import numpy as np

DATA_DIR = "data_preparation"


def load_config():

    with open(os.path.join(DATA_DIR, "pipeline_config.json"), "r") as file:

        return json.load(file)


def patch_masif_chemistry(config):

    from default_config import chemistry
    from triangulation import computeHydrophobicity

    for residue_name, hydropathy in config["hydropathy"].items():

        chemistry.polarHydrogens[residue_name] = ["H"]
        computeHydrophobicity.kd_scale[residue_name] = hydropathy

    for atom_name in config["phosphate_oxygens"]:

        chemistry.acceptorAngleAtom[atom_name] = "P"


def read_ptm_atoms(pdb_file, ptm_names):

    ptm_atoms = {}

    with open(pdb_file, "r") as file:

        for line in file:

            if not line.startswith(("ATOM  ", "HETATM")):

                continue

            if line[17:20].strip() not in ptm_names:

                continue

            key = (line[21], str(int(line[22:26])))

            ptm_atoms.setdefault(key, {})[line[12:16].strip()] = (
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54])
            )

    return ptm_atoms


def make_standin_pdb(pdb_file, standin_file, ptm_names, phosphate_atoms):

    with open(pdb_file, "r") as file:

        lines = file.read().splitlines()

    kept = []

    for line in lines:

        if line.startswith(("ATOM  ", "HETATM")) and line[17:20].strip() in ptm_names:

            if line[12:16].strip() in phosphate_atoms:

                continue

            line = "ATOM  " + line[6:17] + "SER" + line[20:]

        kept.append(line)

    with open(standin_file, "w") as file:

        file.write("\\n".join(kept) + "\\n")


def parse_pqr_row(line):

    fields = line.split()

    if len(fields) == 0 or fields[0] != "ATOM":

        return None

    if len(fields) == 11:

        return {
            "name": fields[2],
            "chain": fields[4],
            "res_id": fields[5],
            "charge": float(fields[9])
        }

    if len(fields) == 10:

        return {
            "name": fields[2],
            "chain": None,
            "res_id": fields[4],
            "charge": float(fields[8])
        }

    raise RuntimeError("Unexpected PQR row format: " + line)


def find_ptm_key(row, ptm_atoms):

    if row["chain"] is not None:

        key = (row["chain"], row["res_id"])

        return key if key in ptm_atoms else None

    candidates = [key for key in ptm_atoms if key[1] == row["res_id"]]

    if len(candidates) > 1:

        raise RuntimeError(
            "PQR has no chain column and residue %s is ambiguous" % row["res_id"]
        )

    return candidates[0] if candidates else None


def patch_pqr_for_ptm(pqr_lines, ptm_atoms, phosphate_atoms, total_charge):

    if len(ptm_atoms) == 0:

        return list(pqr_lines), {}

    output = []
    summary = {}
    residue_rows = {}
    has_chain = {}
    max_serial = 0

    for line_number, line in enumerate(pqr_lines):

        row = parse_pqr_row(line)

        if row is None:

            continue

        max_serial = max(max_serial, int(line.split()[1]))

        key = find_ptm_key(row, ptm_atoms)

        if key is not None:

            residue_rows.setdefault(key, []).append(line_number)
            has_chain[key] = row["chain"] is not None

    for key in ptm_atoms:

        if key not in residue_rows:

            raise RuntimeError(
                "pdb2pqr dropped the PTM residue %s%s" % key
            )

    drop = set()
    additions = {}

    for key, row_numbers in residue_rows.items():

        net = 0.0

        for row_number in row_numbers:

            row = parse_pqr_row(pqr_lines[row_number])

            if row["name"] == "HG":

                drop.add(row_number)

            else:

                net += row["charge"]

        oxygens = [name for name in phosphate_atoms if name != "P"]
        oxygen_charge = round((total_charge - net) / len(oxygens), 4)
        assigned = 0.0

        new_rows = []

        for atom_name in phosphate_atoms:

            max_serial += 1

            x, y, z = ptm_atoms[key][atom_name]

            if atom_name == "P":

                charge, radius = 0.0, 1.8

            else:

                charge, radius = oxygen_charge, 1.4

                if atom_name == oxygens[-1]:

                    charge = round(total_charge - net - assigned, 4)

                assigned += charge

            if has_chain[key]:

                residue_label = "%s %s" % (key[0], key[1])

            else:

                residue_label = "%s" % key[1]

            new_rows.append(
                "ATOM %d %s SEP %s %.3f %.3f %.3f %.4f %.4f"
                % (max_serial, atom_name, residue_label, x, y, z, charge, radius)
            )

        additions[max(row_numbers)] = new_rows

        summary[key] = {
            "net_before_phosphate": net,
            "oxygen_charge": oxygen_charge
        }

    for line_number, line in enumerate(pqr_lines):

        if line_number not in drop:

            output.append(line)

        if line_number in additions:

            output.extend(additions[line_number])

    return output, summary


def run_program(args, directory, name):

    process = Popen(args, stdout=PIPE, stderr=PIPE, cwd=directory)
    stdout, stderr = process.communicate()

    if process.returncode != 0:

        raise RuntimeError(
            "%s failed (exit %d): %s"
            % (name, process.returncode, stderr.decode("utf-8")[-500:])
        )


def compute_apbs_with_ptm(vertices, pdb_file, tmp_file_base, config):

    from default_config.global_vars import apbs_bin, pdb2pqr_bin, multivalue_bin

    directory = os.path.dirname(tmp_file_base) + "/"
    filename_base = os.path.basename(tmp_file_base)
    standin_name = filename_base + "_standin.pdb"

    ptm_names = set(config["hydropathy"].keys())
    phosphate_atoms = ["P"] + config["phosphate_oxygens"]

    ptm_atoms = read_ptm_atoms(pdb_file, ptm_names)

    make_standin_pdb(
        pdb_file,
        os.path.join(directory, standin_name),
        ptm_names,
        set(phosphate_atoms)
    )

    run_program(
        [
            pdb2pqr_bin,
            "--ff=parse",
            "--whitespace",
            "--noopt",
            "--apbs-input",
            standin_name,
            filename_base
        ],
        directory,
        "pdb2pqr"
    )

    with open(tmp_file_base, "r") as file:

        pqr_lines = file.read().splitlines()

    pqr_lines, summary = patch_pqr_for_ptm(
        pqr_lines,
        ptm_atoms,
        phosphate_atoms,
        config["phosphate_charge"]
    )

    with open(tmp_file_base, "w") as file:

        file.write("\\n".join(pqr_lines) + "\\n")

    print("PQR patched for PTM residues: %s" % summary)

    run_program([apbs_bin, filename_base + ".in"], directory, "apbs")

    with open(tmp_file_base + ".csv", "w") as file:

        for vertex in vertices:

            file.write("%s,%s,%s\\n" % (vertex[0], vertex[1], vertex[2]))

    run_program(
        [
            multivalue_bin,
            filename_base + ".csv",
            filename_base + ".dx",
            filename_base + "_out.csv"
        ],
        directory,
        "multivalue"
    )

    charges = np.zeros(len(vertices))

    with open(tmp_file_base + "_out.csv", "r") as file:

        for index, line in enumerate(file.readlines()):

            charges[index] = float(line.split(",")[3])

    return charges


def stage_mesh(structure_id, config):

    import pymesh
    from default_config.masif_opts import masif_opts
    from input_output.extractPDB import extractPDB
    from triangulation.computeMSMS import computeMSMS
    from triangulation.fixmesh import fix_mesh
    from triangulation.compute_normal import compute_normal

    patch_masif_chemistry(config)

    pdb_id, chain_ids = structure_id.split("_")

    os.makedirs(masif_opts["pdb_chain_dir"], exist_ok=True)

    chain_pdb = os.path.join(masif_opts["pdb_chain_dir"], structure_id + ".pdb")

    extractPDB(masif_opts["raw_pdb_dir"] + pdb_id + ".pdb", chain_pdb, chain_ids)

    vertices1, faces1, normals1, names1, areas1 = computeMSMS(
        chain_pdb,
        protonate = True
    )

    mesh = pymesh.form_mesh(vertices1, faces1)
    regular_mesh = fix_mesh(mesh, masif_opts["mesh_res"])
    vertex_normal = compute_normal(regular_mesh.vertices, regular_mesh.faces)

    np.savez(
        os.path.join(DATA_DIR, "mesh_" + structure_id + ".npz"),
        msms_vertices = vertices1,
        msms_names = np.array(names1),
        vertices = regular_mesh.vertices,
        faces = regular_mesh.faces,
        normals = vertex_normal
    )

    print("MSMS vertices: %d | regular mesh vertices: %d"
          % (len(vertices1), len(regular_mesh.vertices)))


def stage_features(structure_id, config):

    from default_config.masif_opts import masif_opts
    from input_output.save_ply import save_ply
    from triangulation.computeCharges import computeCharges, assignChargesToNewMesh
    from triangulation.computeHydrophobicity import computeHydrophobicity

    patch_masif_chemistry(config)

    mesh_data = np.load(os.path.join(DATA_DIR, "mesh_" + structure_id + ".npz"))

    msms_vertices = mesh_data["msms_vertices"]
    msms_names = [str(name) for name in mesh_data["msms_names"]]
    vertices = mesh_data["vertices"]
    faces = mesh_data["faces"]
    normals = mesh_data["normals"]

    chain_base = os.path.join(masif_opts["pdb_chain_dir"], structure_id)

    vertex_hbond = computeCharges(chain_base, msms_vertices, msms_names)
    vertex_hphob = computeHydrophobicity(msms_names)

    vertex_hbond = assignChargesToNewMesh(vertices, msms_vertices, vertex_hbond, masif_opts)
    vertex_hphob = assignChargesToNewMesh(vertices, msms_vertices, vertex_hphob, masif_opts)

    tmp_dir = tempfile.mkdtemp()
    tmp_pdb = os.path.join(tmp_dir, structure_id + ".pdb")
    shutil.copy(chain_base + ".pdb", tmp_pdb)

    vertex_charges = compute_apbs_with_ptm(
        vertices,
        tmp_pdb,
        os.path.join(tmp_dir, structure_id),
        config
    )

    os.makedirs(masif_opts["ply_chain_dir"], exist_ok=True)

    save_ply(
        os.path.join(masif_opts["ply_chain_dir"], structure_id + ".ply"),
        vertices,
        faces,
        normals = normals,
        charges = vertex_charges,
        normalize_charges = True,
        hbond = vertex_hbond,
        hphob = vertex_hphob,
        iface = np.zeros(len(vertices))
    )

    ptm_names = set(config["hydropathy"].keys())
    ptm_atoms = read_ptm_atoms(chain_base + ".pdb", ptm_names)
    phosphate = [
        xyz
        for atoms in ptm_atoms.values()
        for name, xyz in atoms.items()
        if name == "P" or name in config["phosphate_oxygens"]
    ]

    report = {
        "n_vertices": int(len(vertices)),
        "charge_min": float(vertex_charges.min()),
        "charge_max": float(vertex_charges.max()),
        "hbond_min": float(vertex_hbond.min()),
        "hbond_max": float(vertex_hbond.max()),
        "hphob_min": float(vertex_hphob.min()),
        "hphob_max": float(vertex_hphob.max()),
        "has_ptm": len(phosphate) > 0
    }

    if phosphate:

        phosphate = np.array(phosphate)

        distances = np.linalg.norm(
            vertices[:, None, :] - phosphate[None, :, :],
            axis = 2
        ).min(axis = 1)

        near = distances < 3.0

        report["n_near_ptm"] = int(near.sum())

        if near.any():

            report["charge_near_ptm"] = float(vertex_charges[near].mean())
            report["charge_elsewhere"] = float(vertex_charges[~near].mean())
            sep_values = list(config["hydropathy"].values())
            report["n_near_ptm_with_ptm_hydropathy"] = int(sum(
                np.isclose(vertex_hphob[near], value, atol = 1e-3).sum()
                for value in sep_values
            ))

    with open(os.path.join(DATA_DIR, "features_" + structure_id + ".json"), "w") as file:

        json.dump(report, file)

    print("Feature report: %s" % report)


if __name__ == "__main__":

    stage_name = sys.argv[1]
    structure_id = sys.argv[2]
    config = load_config()

    if stage_name == "mesh":

        stage_mesh(structure_id, config)

    elif stage_name == "features":

        stage_features(structure_id, config)

    else:

        sys.exit("Unknown stage: " + stage_name)
'''

CUSTOM_PARAMS_TEXT = '''custom_params = {}
custom_params["model_dir"] = "nn_models/sc05/all_feat/model_data/"
custom_params["desc_dir"] = "data_preparation/descriptors/"
custom_params["feat_mask"] = [1.0, 1.0, 1.0, 1.0, 1.0]
'''


def find_modified_residues(pdb_file):

    lines, residues = read_pdb_residues(pdb_file)

    return sorted(set(
        residue["res_name"]
        for residue in residues
        if residue["res_name"] not in STANDARD_RESIDUES
    ))


def masif_build_surface(protonated_pdb, pdb_id, output_dir, chain_id = "A"):

    print("\nBUILDING SURFACE MESH (MASIF STEP 3)")
    print("=" * 70)

    protonated_pdb = check_structure_arguments(protonated_pdb, pdb_id, chain_id)

    output_dir = Path(output_dir).resolve()
    structure_id = f"{pdb_id}_{chain_id}"

    config = {
        "hydropathy": {"SEP": SEP_HYDROPATHY},
        "phosphate_oxygens": SEP_PHOSPHATE_OXYGENS,
        "phosphate_charge": SEP_PHOSPHATE_CHARGE
    }

    write_text_file(
        output_dir / "pipeline_config.json",
        json.dumps(config, indent = 2)
    )

    write_text_file(
        output_dir / "pipeline_surface.py",
        SURFACE_SCRIPT
    )

    print(f"Structure: {structure_id}")

    print("\nSTARTING MSMS")
    print("-" * 70)

    run_masif_docker(
        [
            f"python data_preparation/pipeline_surface.py mesh {structure_id}"
        ],
        output_dir,
        "MaSIF Step 3 (surface mesh)"
    )

    mesh_file = output_dir / f"mesh_{structure_id}.npz"
    pdb_chain_file = output_dir / "01-benchmark_pdbs" / f"{structure_id}.pdb"

    check_expected_files(
        [mesh_file, pdb_chain_file],
        "MaSIF Step 3"
    )

    mesh_data = np.load(mesh_file)

    n_vertices = len(mesh_data["vertices"])
    n_faces = len(mesh_data["faces"])

    if n_vertices == 0 or n_faces == 0:

        raise RuntimeError(
            f"MSMS produced an empty mesh for {structure_id}"
        )

    surface_atoms = set()

    for name in mesh_data["msms_names"]:

        fields = str(name).split("_")

        surface_atoms.add((fields[3], fields[4]))

    for residue_name in find_modified_residues(pdb_chain_file):

        if residue_name not in SUPPORTED_PTMS:

            continue

        phosphate_on_surface = [
            atom_name
            for (name, atom_name) in surface_atoms
            if name == residue_name and atom_name in PHOSPHATE_ATOMS
        ]

        if not phosphate_on_surface:

            raise RuntimeError(
                f"{residue_name} is in the structure but none of its "
                "phosphate atoms reached the surface (hole in the mesh)"
            )

        print(f"{residue_name} phosphate atoms on surface: {sorted(phosphate_on_surface)}")

    print("\nSURFACE MESH OBTAINED SUCCESFULLY")
    print("=" * 70)
    print(f"Structure: {structure_id}")
    print(f"Vertices: {n_vertices}")
    print(f"Faces: {n_faces}")
    print(f"Mesh file: {mesh_file}")

    return {
        "mesh_file": str(mesh_file),
        "pdb_file": str(pdb_chain_file),
        "n_vertices": int(n_vertices)
    }


def masif_compute_features(pdb_id, output_dir, chain_id = "A"):

    print("\nCOMPUTING SURFACE FEATURES (MASIF STEP 4)")
    print("=" * 70)

    if SEP_PHOSPHATE_CHARGE is None or SEP_HYDROPATHY is None:

        raise ValueError(
            "SEP_PHOSPHATE_CHARGE and SEP_HYDROPATHY must be set "
            "before the features can be computed."
        )

    output_dir = Path(output_dir).resolve()
    structure_id = f"{pdb_id}_{chain_id}"

    print(f"Structure: {structure_id}")
    print(f"SEP phosphate charge: {SEP_PHOSPHATE_CHARGE}")
    print(f"SEP hydropathy: {SEP_HYDROPATHY}")

    print("\nSTARTING HYDROGEN BONDS, HYDROPATHY AND APBS")
    print("-" * 70)

    run_masif_docker(
        [
            f"python data_preparation/pipeline_surface.py features {structure_id}"
        ],
        output_dir,
        "MaSIF Step 4 (features)"
    )

    ply_file = output_dir / "01-benchmark_surfaces" / f"{structure_id}.ply"
    report_file = output_dir / f"features_{structure_id}.json"

    check_expected_files(
        [ply_file, report_file],
        "MaSIF Step 4"
    )

    with open(report_file, "r") as file:

        report = json.load(file)

    problems = []

    if report["n_vertices"] == 0:

        problems.append("the surface has no vertices")

    if report["charge_min"] == report["charge_max"]:

        problems.append("electrostatics are constant (APBS did not run properly)")

    if report["has_ptm"]:

        if "charge_near_ptm" not in report:

            problems.append("no surface vertices lie near the PTM")

        elif report["charge_near_ptm"] >= report["charge_elsewhere"]:

            problems.append(
                "the surface near the phosphate is not more negative than "
                "the rest of the peptide (phosphate charge not applied)"
            )

        elif report["n_near_ptm_with_ptm_hydropathy"] == 0:

            problems.append(
                "the vertices at the PTM do not carry the SEP hydropathy"
            )

    if problems:

        raise RuntimeError(
            f"MaSIF Step 4 check failed for {structure_id}: "
            + "; ".join(problems)
        )

    print("\nSURFACE FEATURES OBTAINED SUCCESFULLY")
    print("=" * 70)
    print(f"Structure: {structure_id}")
    print(f"Surface file: {ply_file}")
    print(f"Vertices: {report['n_vertices']}")

    if "charge_near_ptm" in report:

        print(
            f"Mean electrostatic potential near PTM: {report['charge_near_ptm']:.3f} "
            f"| elsewhere: {report['charge_elsewhere']:.3f}"
        )

    return {
        "surface_file": str(ply_file),
        "report": report
    }


def masif_extract_patches(pdb_id, output_dir, chain_id = "A"):

    print("\nEXTRACTING SURFACE PATCHES (MASIF STEP 5)")
    print("=" * 70)

    output_dir = Path(output_dir).resolve()
    structure_id = f"{pdb_id}_{chain_id}"

    print(f"Structure: {structure_id}")

    print("\nSTARTING MASIF PRECOMPUTATION")
    print("-" * 70)

    run_masif_docker(
        [
            f"python {MASIF_SOURCE_DIR}/data_preparation/"
            f"04-masif_precompute.py masif_ppi_search {structure_id}"
        ],
        output_dir,
        "MaSIF Step 5 (patches)"
    )

    precomputation_dir = (
        output_dir
        / "04b-precomputation_12A"
        / "precomputation"
        / structure_id
    )

    expected_files = [
        precomputation_dir / "p1_X.npy",
        precomputation_dir / "p1_Y.npy",
        precomputation_dir / "p1_Z.npy",
        precomputation_dir / "p1_input_feat.npy",
        precomputation_dir / "p1_rho_wrt_center.npy",
        precomputation_dir / "p1_theta_wrt_center.npy",
        precomputation_dir / "p1_mask.npy",
        precomputation_dir / "p1_list_indices.npy"
    ]

    check_expected_files(expected_files, "MaSIF Step 5")

    input_feat = np.load(precomputation_dir / "p1_input_feat.npy")
    n_vertices = len(np.load(precomputation_dir / "p1_X.npy"))

    problems = []

    if input_feat.ndim != 3 or input_feat.shape[2] != 5:
        problems.append(f"input features have shape {input_feat.shape}, expected (n, k, 5)")

    if len(input_feat) != n_vertices:
        problems.append("there is not one patch per vertex")

    if not np.isfinite(input_feat).all():
        problems.append("input features contain NaN or infinity")

    if problems:
        raise RuntimeError(
            f"MaSIF Step 5 check failed for {structure_id}: "
            + "; ".join(problems)
        )

    print("\nPATCHES OBTAINED SUCCESFULLY")
    print("=" * 70)
    print(f"Structure: {structure_id}")
    print(f"Patches: {n_vertices}")
    print(f"Patch input shape: {input_feat.shape}")
    print(f"Feature directory: {precomputation_dir}")

    return {
        "feature_directory": str(precomputation_dir),
        "n_vertices": int(n_vertices)
    }


def masif_compute_descriptors(pdb_id, output_dir, chain_id = "A"):

    print("\nCOMPUTING DESCRIPTORS (MASIF STEP 6)")
    print("=" * 70)

    output_dir = Path(output_dir).resolve()
    structure_id = f"{pdb_id}_{chain_id}"

    write_text_file(
        output_dir / f"{MASIF_PARAMS_MODULE}.py",
        CUSTOM_PARAMS_TEXT
    )

    print(f"Structure: {structure_id}")

    print("\nSTARTING MASIF-SEARCH NETWORK")
    print("-" * 70)

    run_masif_docker(
        [
            "test -f nn_models/sc05/all_feat/model_data/model.index",
            f"python {MASIF_SOURCE_DIR}/masif_ppi_search/"
            f"masif_ppi_search_comp_desc.py {MASIF_PARAMS_MODULE} {structure_id}"
        ],
        output_dir,
        "MaSIF Step 6 (descriptors)"
    )

    descriptor_dir = output_dir / "descriptors" / structure_id
    straight_file = descriptor_dir / "p1_desc_straight.npy"
    flipped_file = descriptor_dir / "p1_desc_flipped.npy"

    check_expected_files([straight_file, flipped_file], "MaSIF Step 6")

    straight = np.load(straight_file)
    flipped = np.load(flipped_file)

    problems = []

    for label, array in (("straight", straight), ("flipped", flipped)):

        if array.ndim != 2 or array.shape[1] != DESCRIPTOR_SIZE:

            problems.append(f"{label} descriptors have shape {array.shape}")

        elif not np.isfinite(array).all():

            problems.append(f"{label} descriptors contain NaN or infinity")

    if not problems and straight.shape != flipped.shape:

        problems.append("straight and flipped descriptors differ in shape")

    if problems:

        raise RuntimeError(
            f"MaSIF Step 6 check failed for {structure_id}: "
            + "; ".join(problems)
        )

    print("\nDESCRIPTORS OBTAINED SUCCESFULLY")
    print("=" * 70)
    print(f"Structure: {structure_id}")
    print(f"Descriptors: {straight.shape[0]} x {straight.shape[1]}")

    return {
        "straight": str(straight_file),
        "flipped": str(flipped_file),
        "n_vertices": int(straight.shape[0])
    }


def masif_invert_target(descriptors):

    flipped = np.load(descriptors["flipped"])
    straight = np.load(descriptors["straight"])

    if np.allclose(flipped, straight):

        raise RuntimeError(
            "Flipped and straight descriptors are identical; "
            "the target was not inverted."
        )

    print("\nTARGET INVERTED (MASIF STEP 7)")
    print("=" * 70)
    print(f"Inverted descriptors: {flipped.shape}")
    print(
        "Mean distance straight vs inverted: "
        f"{np.linalg.norm(flipped - straight, axis = 1).mean():.3f}"
    )

    return flipped


def select_target_vertices(protonated_pdb, feature_directory, radius = TARGET_FOCUS_RADIUS):

    feature_directory = Path(feature_directory)

    coordinates = np.stack(
        [
            np.load(feature_directory / "p1_X.npy"),
            np.load(feature_directory / "p1_Y.npy"),
            np.load(feature_directory / "p1_Z.npy")
        ],
        axis = 1
    )

    lines, residues = read_pdb_residues(protonated_pdb)

    ptm_coordinates = [
        position
        for residue in residues
        if residue["res_name"] in PHOSPHO_RESIDUES
        for atom_name, position in residue["atoms"].items()
        if atom_name in PHOSPHATE_ATOMS
    ]

    if not ptm_coordinates:

        print("No PTM found: searching with every target vertex.")

        return np.arange(len(coordinates)), coordinates

    ptm_coordinates = np.array(ptm_coordinates)

    distances = np.linalg.norm(
        coordinates[:, None, :] - ptm_coordinates[None, :, :],
        axis = 2
    ).min(axis = 1)

    focus_vertices = np.where(distances <= radius)[0]

    if len(focus_vertices) == 0:

        raise RuntimeError(
            f"No surface vertex lies within {radius} A of the PTM."
        )

    print(
        f"Searching with {len(focus_vertices)} of {len(coordinates)} "
        f"target vertices (within {radius} A of the PTM)."
    )

    return focus_vertices, coordinates


def count_ca_atoms(pdb_text):

    return sum(
        1 for line in pdb_text.splitlines()
        if line.startswith("ATOM") and line[12:16] == " CA "
    )


def download_alphafold_structure(gene_name, uniprot_id, output_dir = SCAFFOLD_DIR):

    output_dir = Path(output_dir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    output_file = output_dir / f"{gene_name}_{uniprot_id}.pdb"

    if output_file.is_file() and output_file.stat().st_size > 0:

        print(f"{gene_name} ({uniprot_id}): already downloaded.")

        return output_file

    local_models = sorted(
        ALPHAFOLD_BINDER_DIR.glob(f"AF-{uniprot_id}-F1-model_v*.pdb")
    ) if ALPHAFOLD_BINDER_DIR.is_dir() else []

    if local_models:

        shutil.copy2(local_models[-1], output_file)

        print(f"{gene_name} ({uniprot_id}): copied from {local_models[-1]}")

        return output_file

    urls = []

    try:

        response = requests.get(
            f"{ALPHAFOLD_API_URL}/{uniprot_id}",
            timeout = 60
        )

        response.raise_for_status()

        entries = response.json()

        if entries and entries[0].get("pdbUrl"):

            urls.append(entries[0]["pdbUrl"])

    except (requests.RequestException, ValueError) as error:

        print(f"{gene_name}: AlphaFold API lookup failed ({error}).")

    for version in ALPHAFOLD_FILE_VERSIONS:

        urls.append(
            f"{ALPHAFOLD_FILE_URL}/AF-{uniprot_id}-F1-model_v{version}.pdb"
        )

    for url in urls:

        try:

            response = requests.get(url, timeout = 300)

        except requests.RequestException as error:

            print(f"{gene_name}: {url} failed ({error}).")

            continue

        if response.status_code != 200 or count_ca_atoms(response.text) == 0:

            continue

        temporary_file = output_file.with_suffix(".part")

        with open(temporary_file, "w", newline = "\n") as file:

            file.write(response.text)

        temporary_file.replace(output_file)

        print(f"{gene_name} ({uniprot_id}): downloaded {url}")

        return output_file

    raise RuntimeError(
        f"Could not download the AlphaFold model of {gene_name} ({uniprot_id})."
    )


def download_alphafold_library(library_proteins, output_dir = SCAFFOLD_DIR):

    print("\nDOWNLOADING SCAFFOLD STRUCTURES (ALPHAFOLD DB)")
    print("=" * 70)

    scaffold_pdbs = []
    failed = []

    for gene_name, uniprot_id in library_proteins:

        try:

            scaffold_pdb = download_alphafold_structure(
                gene_name,
                uniprot_id,
                output_dir
            )

        except RuntimeError as error:

            print(f"FAILED: {error}")

            failed.append(f"{gene_name} ({uniprot_id})")

            continue

        n_residues = count_ca_atoms(scaffold_pdb.read_text())

        print(f"  {n_residues} residues")

        if n_residues > LARGE_PROTEIN_RESIDUES:

            print(
                f"  WARNING: {gene_name} has more than {LARGE_PROTEIN_RESIDUES} "
                f"residues; its surface will take a long time and much memory."
            )

        scaffold_pdbs.append(scaffold_pdb)

    if not scaffold_pdbs:

        raise RuntimeError("No scaffold structure could be downloaded.")

    print("\nSCAFFOLD STRUCTURES OBTAINED SUCCESFULLY")
    print("=" * 70)
    print(f"Structures: {len(scaffold_pdbs)} ready, {len(failed)} failed")

    for name in failed:

        print(f"FAILED: {name}")

    return scaffold_pdbs


def make_scaffold_ids(scaffold_pdbs):

    scaffold_ids = []

    for scaffold_pdb in scaffold_pdbs:

        scaffold_id = re.sub(r"[^A-Za-z0-9]", "", Path(scaffold_pdb).stem)

        if not scaffold_id:

            raise ValueError(f"Cannot make a scaffold id from {scaffold_pdb}")

        if scaffold_id in scaffold_ids:

            raise ValueError(
                f"Two scaffolds give the same id {scaffold_id}: {scaffold_pdb}"
            )

        scaffold_ids.append(scaffold_id)

    return scaffold_ids


def first_chain_of(pdb_file):

    lines, residues = read_pdb_residues(pdb_file)

    return residues[0]["chain"]


def masif_build_library(scaffold_pdbs, library_dir):

    print("\nBUILDING SCAFFOLD LIBRARY (MASIF STEP 8)")
    print("=" * 70)

    library_dir = Path(library_dir).resolve()

    library_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    rows = []
    failed = []

    scaffold_ids = make_scaffold_ids(scaffold_pdbs)

    for index, scaffold_pdb in enumerate(scaffold_pdbs, start = 1):

        scaffold_pdb = Path(scaffold_pdb)
        scaffold_id = scaffold_ids[index - 1]
        scaffold_dir = library_dir / scaffold_id

        print(f"\nScaffold {index}/{len(scaffold_pdbs)}: {scaffold_pdb.name} -> {scaffold_id}")
        print("-" * 70)

        try:

            chain_id = first_chain_of(scaffold_pdb)

            descriptor_file = (
                scaffold_dir
                / "descriptors"
                / f"{scaffold_id}_{chain_id}"
                / "p1_desc_straight.npy"
            )

            if descriptor_file.is_file():

                print("Already built; skipping.")

            else:

                protonated = masif_protonate(
                    scaffold_pdb,
                    scaffold_id,
                    scaffold_dir,
                    chain_id
                )

                masif_build_surface(
                    protonated["protonated_pdb"],
                    scaffold_id,
                    scaffold_dir,
                    chain_id
                )

                masif_compute_features(scaffold_id, scaffold_dir, chain_id)
                masif_extract_patches(scaffold_id, scaffold_dir, chain_id)
                masif_compute_descriptors(scaffold_id, scaffold_dir, chain_id)

            rows.append({
                "scaffold_id": scaffold_id,
                "structure_id": f"{scaffold_id}_{chain_id}",
                "source_pdb": str(scaffold_pdb),
                "n_vertices": len(np.load(descriptor_file))
            })

        except (RuntimeError, ValueError, NotImplementedError) as error:

            print(f"SCAFFOLD FAILED: {error}")

            failed.append(f"{scaffold_pdb.name}: {error}")

    if not rows:

        raise RuntimeError(
            "No scaffold could be processed:\n" + "\n".join(failed)
        )

    index_file = library_dir / "library_index.csv"

    with open(index_file, "w", newline = "") as file:

        writer = csv.DictWriter(
            file,
            fieldnames = ["scaffold_id", "structure_id", "source_pdb", "n_vertices"]
        )

        writer.writeheader()
        writer.writerows(rows)

    print("\nSCAFFOLD LIBRARY OBTAINED SUCCESFULLY")
    print("=" * 70)
    print(f"Scaffolds: {len(rows)} built, {len(failed)} failed")
    print(f"Index file: {index_file}")

    for message in failed:

        print(f"FAILED: {message}")

    return {
        "library_dir": str(library_dir),
        "index_file": str(index_file),
        "n_scaffolds": len(rows),
        "failed": failed
    }


def masif_search(
    target_descriptors,
    target_coordinates,
    library_dir,
    output_file,
    focus_vertices = None,
    top_n = 1000,
    pairs_file = None,
    top_pairs = 1500
):

    print("\nSEARCHING SCAFFOLD LIBRARY (MASIF STEP 9)")
    print("=" * 70)

    library_dir = Path(library_dir).resolve()
    index_file = library_dir / "library_index.csv"

    if not index_file.is_file():

        raise FileNotFoundError(
            f"Library index not found: {index_file}. Run Step 8 first."
        )

    with open(index_file, "r", newline = "") as file:

        rows = list(csv.DictReader(file))

    if focus_vertices is None:

        focus_vertices = np.arange(len(target_descriptors))

    query = np.asarray(target_descriptors[focus_vertices], dtype = np.float32)
    query_squared = (query ** 2).sum(axis = 1)

    results = []
    pairs = []

    for row in rows:

        scaffold_dir = library_dir / row["scaffold_id"]
        feature_dir = (
            scaffold_dir
            / "04b-precomputation_12A"
            / "precomputation"
            / row["structure_id"]
        )

        library = np.load(
            scaffold_dir / "descriptors" / row["structure_id"] / "p1_desc_straight.npy"
        ).astype(np.float32)

        if library.shape[1] != query.shape[1]:

            raise ValueError(
                f"Descriptor size mismatch for {row['scaffold_id']}: "
                f"{library.shape[1]} vs {query.shape[1]}"
            )

        squared = (
            query_squared[:, None]
            + (library ** 2).sum(axis = 1)[None, :]
            - 2.0 * query @ library.T
        )

        np.maximum(squared, 0.0, out = squared)

        if pairs_file is not None:

            flat = squared.ravel()
            count = min(top_pairs, flat.size)

            if count < flat.size:

                chosen = np.argpartition(flat, count - 1)[:count]

            else:

                chosen = np.arange(flat.size)

            for flat_position in chosen:

                query_position, library_position = divmod(
                    int(flat_position),
                    squared.shape[1]
                )

                pairs.append((
                    float(flat[flat_position]),
                    row["scaffold_id"],
                    int(focus_vertices[query_position]),
                    library_position
                ))

        flat_index = int(np.argmin(squared))
        query_index, library_index = divmod(flat_index, squared.shape[1])

        target_vertex = int(focus_vertices[query_index])

        scaffold_position = [
            float(np.load(feature_dir / f"p1_{axis}.npy")[library_index])
            for axis in ("X", "Y", "Z")
        ]

        results.append({
            "scaffold_id": row["scaffold_id"],
            "source_pdb": row["source_pdb"],
            "distance": float(np.sqrt(squared[query_index, library_index])),
            "target_vertex": target_vertex,
            "scaffold_vertex": int(library_index),
            "target_x": float(target_coordinates[target_vertex][0]),
            "target_y": float(target_coordinates[target_vertex][1]),
            "target_z": float(target_coordinates[target_vertex][2]),
            "scaffold_x": scaffold_position[0],
            "scaffold_y": scaffold_position[1],
            "scaffold_z": scaffold_position[2]
        })

    results.sort(key = lambda result: result["distance"])
    results = results[:top_n]

    for rank, result in enumerate(results, start = 1):

        result["rank"] = rank

    output_file = Path(output_file)

    output_file.parent.mkdir(
        parents = True,
        exist_ok = True
    )

    fieldnames = [
        "rank", "scaffold_id", "source_pdb", "distance",
        "target_vertex", "scaffold_vertex",
        "target_x", "target_y", "target_z",
        "scaffold_x", "scaffold_y", "scaffold_z"
    ]

    with open(output_file, "w", newline = "") as file:

        writer = csv.DictWriter(file, fieldnames = fieldnames)

        writer.writeheader()
        writer.writerows(results)

    if pairs_file is not None:

        pairs.sort(key = lambda pair: pair[0])
        pairs = pairs[:top_pairs]

        rows_by_id = {row["scaffold_id"]: row for row in rows}
        axes_by_scaffold = {}
        pair_rows = []

        for rank, (squared_distance, scaffold_id, target_vertex, scaffold_vertex) in enumerate(pairs, start = 1):

            if scaffold_id not in axes_by_scaffold:

                pair_feature_dir = (
                    library_dir
                    / scaffold_id
                    / "04b-precomputation_12A"
                    / "precomputation"
                    / rows_by_id[scaffold_id]["structure_id"]
                )

                axes_by_scaffold[scaffold_id] = [
                    np.load(pair_feature_dir / f"p1_{axis}.npy")
                    for axis in ("X", "Y", "Z")
                ]

            axes = axes_by_scaffold[scaffold_id]

            pair_rows.append({
                "rank": rank,
                "scaffold_id": scaffold_id,
                "source_pdb": rows_by_id[scaffold_id]["source_pdb"],
                "distance": float(np.sqrt(squared_distance)),
                "target_vertex": target_vertex,
                "scaffold_vertex": scaffold_vertex,
                "target_x": float(target_coordinates[target_vertex][0]),
                "target_y": float(target_coordinates[target_vertex][1]),
                "target_z": float(target_coordinates[target_vertex][2]),
                "scaffold_x": float(axes[0][scaffold_vertex]),
                "scaffold_y": float(axes[1][scaffold_vertex]),
                "scaffold_z": float(axes[2][scaffold_vertex])
            })

        pairs_file = Path(pairs_file)

        pairs_file.parent.mkdir(
            parents = True,
            exist_ok = True
        )

        with open(pairs_file, "w", newline = "") as file:

            writer = csv.DictWriter(file, fieldnames = fieldnames)

            writer.writeheader()
            writer.writerows(pair_rows)

    print("\nLIBRARY SEARCH FINISHED SUCCESFULLY")
    print("=" * 70)
    print(f"Scaffolds searched: {len(rows)}")
    print(f"Scaffolds kept: {len(results)}")
    print(f"Results file: {output_file}")

    if pairs_file is not None:

        print(f"Vertex pairs kept: {len(pair_rows)} | file: {pairs_file}")

        counts = {}

        for pair_row in pair_rows:

            counts[pair_row["scaffold_id"]] = counts.get(pair_row["scaffold_id"], 0) + 1

        print(
            "Pairs per scaffold: "
            + ", ".join(f"{name} {number}" for name, number in sorted(counts.items(), key = lambda item: -item[1]))
        )

    for result in results[:5]:

        print(
            f"#{result['rank']} {result['scaffold_id']} "
            f"({Path(result['source_pdb']).name}) | distance {result['distance']:.3f}"
        )

    return results


def run_masif_track( peptide_pdb, pdb_id, output_dir, expected_modified = None, scaffold_pdbs = None, chain_id = "A", search_library = True):

    print("\nRUNNING MASIF TRACK")
    print("=" * 70)

    check_docker()

    output_dir = Path(output_dir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    results = {}

    results["validation"] = validate_peptide_structure(peptide_pdb, expected_modified)

    results["protonation"] = masif_protonate(
        peptide_pdb,
        pdb_id,
        output_dir,
        chain_id
    )

    results["surface"] = masif_build_surface(
        results["protonation"]["protonated_pdb"],
        pdb_id,
        output_dir,
        chain_id
    )

    results["features"] = masif_compute_features(pdb_id, output_dir, chain_id)
    results["patches"] = masif_extract_patches(pdb_id, output_dir, chain_id)
    results["descriptors"] = masif_compute_descriptors(pdb_id, output_dir, chain_id)

    inverted_target = masif_invert_target(results["descriptors"])
    results["inverted_target"] = inverted_target

    if not search_library:

        print("\nLibrary search not requested; stopping after Step 7.")

        return results

    library_index = MASIF_LIBRARY_DIR / "library_index.csv"

    if scaffold_pdbs:

        results["library"] = masif_build_library(scaffold_pdbs, MASIF_LIBRARY_DIR)

    elif not library_index.is_file():

        print("\nNo scaffold library available; stopping after Step 7.")

        return results

    focus_vertices, coordinates = select_target_vertices(
        results["protonation"]["protonated_pdb"],
        results["patches"]["feature_directory"]
    )

    results["hits"] = masif_search(
        inverted_target,
        coordinates,
        MASIF_LIBRARY_DIR,
        output_dir / f"search_results_{pdb_id}_{chain_id}.csv",
        focus_vertices,
        pairs_file = output_dir / f"search_pairs_{pdb_id}_{chain_id}.csv"
    )

    return results

def report_known_binder(pdb_id, hits):

    binder_name = KNOWN_BINDERS.get(pdb_id)

    if binder_name is None:

        return

    for hit in hits:

        if Path(hit["source_pdb"]).stem.startswith(binder_name + "_"):

            print(
                f"\nKnown binder {binder_name}: rank {hit['rank']} "
                f"of {len(hits)} | distance {hit['distance']:.3f}"
            )

            return

    print(f"\nKnown binder {binder_name} is not among the {len(hits)} hits.")


def search_saved_library(pdb_id = "1YCR", chain_id = "A", top_pairs = 1500):

    output_dir = MASIF_OUTPUT_DIR / pdb_id
    structure_id = f"{pdb_id}_{chain_id}"
    descriptor_dir = output_dir / "descriptors" / structure_id

    descriptors = {
        "straight": str(descriptor_dir / "p1_desc_straight.npy"),
        "flipped": str(descriptor_dir / "p1_desc_flipped.npy")
    }

    inverted_target = masif_invert_target(descriptors)

    focus_vertices, coordinates = select_target_vertices(
        output_dir / "00-raw_pdbs" / f"{pdb_id}.pdb",
        output_dir / "04b-precomputation_12A" / "precomputation" / structure_id
    )

    return masif_search(
        inverted_target,
        coordinates,
        MASIF_LIBRARY_DIR,
        output_dir / f"search_results_{pdb_id}_{chain_id}.csv",
        focus_vertices,
        pairs_file = output_dir / f"search_pairs_{pdb_id}_{chain_id}.csv",
        top_pairs = top_pairs
    )


PHASE4_README_TEXT = """# Phase 4 inputs: output of Phases 2 and 3

Target: {target_structure} ({pdb_id} peptide, chain {chain_id}). Binders: {n_binders} AlphaFold scaffolds.
All files come from the same Docker image ({image}) and the same settings, so descriptors are comparable.
Patch radius is 12 A and all five features are on (feature mask 1,1,1,1,1). masif_opts.py was not modified.

## Naming

- IDs are kept as the pipeline wrote them. The target is `{target_structure}`.
- A binder ID is the gene name plus the UniProt accession with no punctuation, followed by the chain, for example `MDM4O15151_A`.
- `id_map.csv` links every binder ID to its protein, UniProt accession, source file and vertex count.
- Every chain is `A`, matching the chain inside the PDB files.
- All files keep the `p1_` prefix, including those of the binders.

## Folders

- `data_preparation/01-benchmark_pdbs/<ID>.pdb`: protonated chain used to build the surface (hydrogens added; heavy-atom coordinates unchanged).
- `data_preparation/01-benchmark_surfaces/<ID>.ply`: surface with per-vertex charge, hbond, hphob, iface and normals.
- `data_preparation/descriptors/<ID>/`: descriptors, one row per surface vertex, 80 columns.
- `data_preparation/04b-precomputation_12A/precomputation/<ID>/`: {precomputation_text}
- `source_pdbs/`: the original AlphaFold files of the binders. Coordinates in `shortlist.csv` and `search_results_{target_structure}.csv` are in this frame.
- `phase1_predicted/`: the Phase 1 predicted peptide, the frame of the target coordinates.
- `reference/`: the experimental complex, for checking an alignment ({reference_text}).

## Descriptors and inversion: do not flip twice

- Target: `descriptors/{target_structure}/p1_desc_flipped.npy` is already inverted. Use it as it is.
- Inversion is MaSIF's own flip, applied to the input features before the network runs: all five features are negated except hydropathy, and the patch angles are mirrored.
- So no column of the 80-dimensional descriptor is left unflipped, and none is flipped afterwards. Do not multiply this file by -1.
- `descriptors/{target_structure}/p1_desc_straight.npy` is the target without inversion. It is included for reference only.
- Binders: `descriptors/<ID>/p1_desc_straight.npy` is not inverted. Use it as it is. Binder flipped files are not exported.

## Shortlist

- `shortlist.csv`, best first: `binder_id,descriptor_distance,vertex_index,target_vertex,source_file`.
- descriptor_distance is the smallest Euclidean distance between the inverted target descriptor of any target vertex and the straight descriptor of any binder vertex. Smaller is better.
- vertex_index is the binder vertex of that best pair. It indexes the rows of the binder's descriptor file and the vertices of its .ply file.
- target_vertex is the target vertex of the same pair. {focus_text}
- `search_results_{target_structure}.csv` is the original file, with the x, y, z coordinates of both vertices.
- `shortlist_patches.csv`: the {n_pairs} closest vertex pairs over the whole library, best first, with the same columns as `shortlist.csv`. A binder can appear many times, neighbouring vertices of one region are near duplicates, and a few binders can fill much of the list. These pairs are the starting points for alignment.
- `search_pairs_{target_structure}.csv`: the same pairs with the x, y, z coordinates of both vertices.
- {known_text}
- {missing_text}

## Caveats

- Scaffolds are full-length AlphaFold models used without trimming. Disordered, low-confidence regions add surface vertices. The confidence of each residue (pLDDT) is in the B-factor column of the files in `source_pdbs/`.
- `p1_sc_labels.npy` is not produced. It is not created for a single peptide in this pipeline.
- The pretrained network was trained on protein-protein interfaces and never saw phosphate patches.

## Phosphorylated residues

This export contains no phosphorylated residue, so none of the following affects it. It applies to peptides with SEP (for example 1YWT) when the same pipeline is run on them.

- Stock `reduce`, `pdb2pqr` and the MaSIF scripts silently drop non-standard residues such as phosphoserine, so these settings were changed.
- A reduce dictionary entry for SEP, and HETATM records converted to ATOM.
- The missing backbone N-H hydrogen of SEP is placed geometrically.
- SEP was added to MaSIF's polar hydrogen, acceptor angle and hydropathy tables. SEP hydropathy is {hydropathy}, an assumption not yet confirmed.
- For pdb2pqr, SEP is treated as SER and the phosphate is added back, with a total phosphate charge of {charge}. This charge is also an assumption not yet confirmed.
"""


def normalise_path(path_text):

    return Path(str(path_text).replace("\\", "/"))


def copy_into(source, destination, copied, missing):

    source = Path(source)
    destination = Path(destination)

    if not source.is_file():

        missing.append(str(source))

        return

    destination.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    shutil.copy2(source, destination)

    copied.append(destination)


def export_for_phase4(
    pdb_id = "1YCR",
    chain_id = "A",
    output_dir = "data/phase4_export",
    include_full_precomputation = False
):

    print("\nEXPORTING PHASE 4 INPUTS")
    print("=" * 70)

    target_structure = f"{pdb_id}_{chain_id}"
    target_dir = MASIF_OUTPUT_DIR / pdb_id
    results_file = target_dir / f"search_results_{target_structure}.csv"

    if not results_file.is_file():

        raise FileNotFoundError(
            f"Search results not found: {results_file}. Run the pipeline first."
        )

    with open(results_file, newline = "") as file:

        hits = list(csv.DictReader(file))

    if not hits:

        raise RuntimeError(f"No hits in {results_file}")

    with open(MASIF_LIBRARY_DIR / "library_index.csv", newline = "") as file:

        index_rows = {row["scaffold_id"]: row for row in csv.DictReader(file)}

    output_dir = Path(output_dir)
    prep_dir = output_dir / "data_preparation"
    precomputation_dir = Path("04b-precomputation_12A") / "precomputation"

    precomputation_files = ["p1_X.npy", "p1_Y.npy", "p1_Z.npy", "p1_iface_labels.npy"]

    if include_full_precomputation:

        precomputation_files += [
            "p1_input_feat.npy", "p1_list_indices.npy", "p1_mask.npy",
            "p1_rho_wrt_center.npy", "p1_theta_wrt_center.npy"
        ]

    structures = [(target_structure, target_dir, True)]

    for hit in hits:

        scaffold_id = hit["scaffold_id"]

        if scaffold_id not in index_rows:

            raise RuntimeError(f"{scaffold_id} is missing from library_index.csv")

        structures.append((
            index_rows[scaffold_id]["structure_id"],
            MASIF_LIBRARY_DIR / scaffold_id,
            False
        ))

    copied = []
    missing = []

    for structure_id, structure_dir, is_target in structures:

        copy_into(
            structure_dir / "01-benchmark_pdbs" / f"{structure_id}.pdb",
            prep_dir / "01-benchmark_pdbs" / f"{structure_id}.pdb",
            copied, missing
        )

        copy_into(
            structure_dir / "01-benchmark_surfaces" / f"{structure_id}.ply",
            prep_dir / "01-benchmark_surfaces" / f"{structure_id}.ply",
            copied, missing
        )

        descriptor_names = ["p1_desc_straight.npy"]

        if is_target:

            descriptor_names.append("p1_desc_flipped.npy")

        for name in descriptor_names:

            copy_into(
                structure_dir / "descriptors" / structure_id / name,
                prep_dir / "descriptors" / structure_id / name,
                copied, missing
            )

        for name in precomputation_files:

            copy_into(
                structure_dir / precomputation_dir / structure_id / name,
                prep_dir / precomputation_dir / structure_id / name,
                copied, missing
            )

    for hit in hits:

        source_pdb = normalise_path(hit["source_pdb"])

        copy_into(
            source_pdb,
            output_dir / "source_pdbs" / source_pdb.name,
            copied, missing
        )

    copy_into(
        Path(f"data/predicted/{pdb_id}_peptide_predicted.pdb"),
        output_dir / "phase1_predicted" / f"{pdb_id}_peptide_predicted.pdb",
        copied, missing
    )

    copy_into(
        results_file,
        output_dir / results_file.name,
        copied, missing
    )

    pairs_file = target_dir / f"search_pairs_{target_structure}.csv"

    copy_into(
        pairs_file,
        output_dir / pairs_file.name,
        copied, missing
    )

    reference_file = Path(f"{pdb_id}_real.pdb")
    reference_found = reference_file.is_file()

    if reference_found:

        copy_into(
            reference_file,
            output_dir / "reference" / reference_file.name,
            copied, missing
        )

    if missing:

        raise FileNotFoundError(
            "Files needed for the export are missing:\n" + "\n".join(missing)
            + "\nIf a search file is missing, run: python Pipeline.py search"
        )

    with open(output_dir / "shortlist.csv", "w", newline = "") as file:

        writer = csv.writer(file)

        writer.writerow([
            "binder_id", "descriptor_distance", "vertex_index",
            "target_vertex", "source_file"
        ])

        for hit in hits:

            writer.writerow([
                hit["scaffold_id"],
                hit["distance"],
                hit["scaffold_vertex"],
                hit["target_vertex"],
                normalise_path(hit["source_pdb"]).name
            ])

    with open(pairs_file, newline = "") as file:

        pair_hits = list(csv.DictReader(file))

    with open(output_dir / "shortlist_patches.csv", "w", newline = "") as file:

        writer = csv.writer(file)

        writer.writerow([
            "binder_id", "descriptor_distance", "vertex_index",
            "target_vertex", "source_file"
        ])

        for hit in pair_hits:

            writer.writerow([
                hit["scaffold_id"],
                hit["distance"],
                hit["scaffold_vertex"],
                hit["target_vertex"],
                normalise_path(hit["source_pdb"]).name
            ])

    with open(output_dir / "id_map.csv", "w", newline = "") as file:

        writer = csv.writer(file)

        writer.writerow([
            "binder_id", "structure_id", "protein", "uniprot_id",
            "source_file", "n_vertices"
        ])

        for hit in hits:

            row = index_rows[hit["scaffold_id"]]
            stem = normalise_path(row["source_pdb"]).stem
            protein, _, uniprot_id = stem.rpartition("_")

            writer.writerow([
                hit["scaffold_id"],
                row["structure_id"],
                protein,
                uniprot_id,
                normalise_path(row["source_pdb"]).name,
                row["n_vertices"]
            ])

    built_proteins = set(
        normalise_path(hit["source_pdb"]).stem.rpartition("_")[0] for hit in hits
    )

    not_built = [
        name for name, _ in LIBRARY_PROTEINS + CONTROL_PROTEINS
        if name not in built_proteins
    ]

    if not_built:

        missing_text = (
            f"Library: {len(hits)} binders. Not in the library (failed to build): "
            + ", ".join(not_built) + "."
        )

    else:

        missing_text = f"Library: {len(hits)} binders, all proteins of the list."

    known_binder = KNOWN_BINDERS.get(pdb_id)
    known_text = "No known binder is set for this target."

    if known_binder is not None:

        known_text = f"Known binder {known_binder} is not among the hits."

        for hit in hits:

            if normalise_path(hit["source_pdb"]).stem.startswith(known_binder + "_"):

                known_text = (
                    f"Known binder {known_binder}: rank {hit['rank']} of {len(hits)}, "
                    f"distance {float(hit['distance']):.3f}. Ranking by the closest single "
                    f"vertex pair is a weak score: check where the pair lies on the binder."
                )

    if include_full_precomputation:

        precomputation_text = "all precomputation files of each structure."

    else:

        precomputation_text = (
            "only the light files (p1_X, p1_Y, p1_Z, p1_iface_labels). "
            "The large ones (p1_input_feat, p1_list_indices, p1_mask, "
            "p1_rho_wrt_center, p1_theta_wrt_center) are left out."
        )

    if reference_found:

        reference_text = f"{reference_file.name}"

    else:

        reference_text = "not included: file not found"

    write_text_file(
        output_dir / "README.md",
        PHASE4_README_TEXT.format(
            target_structure = target_structure,
            pdb_id = pdb_id,
            chain_id = chain_id,
            n_binders = len(hits),
            n_pairs = len(pair_hits),
            image = MASIF_DOCKER_IMAGE,
            precomputation_text = precomputation_text,
            reference_text = reference_text,
            focus_text = "For a peptide without a modified residue every target vertex is searched.",
            known_text = known_text,
            missing_text = missing_text,
            hydropathy = SEP_HYDROPATHY,
            charge = SEP_PHOSPHATE_CHARGE
        )
    )

    archive = shutil.make_archive(
        str(output_dir),
        "zip",
        root_dir = str(output_dir.parent),
        base_dir = output_dir.name
    )

    total_size = sum(path.stat().st_size for path in copied)

    print("\nPHASE 4 INPUTS EXPORTED SUCCESFULLY")
    print("=" * 70)
    print(f"Target: {target_structure} | binders: {len(hits)}")
    print(f"Files copied: {len(copied)} ({total_size / 1e6:.1f} MB)")
    print(f"Folder: {output_dir}")
    print(f"Archive: {archive} ({Path(archive).stat().st_size / 1e6:.1f} MB)")

    return {
        "output_dir": str(output_dir),
        "archive": archive,
        "n_binders": len(hits),
        "n_files": len(copied)
    }


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "search":
        search_saved_library()
        sys.exit(0)
    if len(sys.argv) > 1 and sys.argv[1] == "export":
        export_for_phase4(include_full_precomputation = "full" in sys.argv[2:])
        sys.exit(0)
    scaffold_pdbs = download_alphafold_library(LIBRARY_PROTEINS + CONTROL_PROTEINS)
    for pdb_id in ("1YCR", "1YWT"):
        peptide_file = Path(f"data/predicted/{pdb_id}_peptide_predicted.pdb")
        if not peptide_file.is_file():
            _, peptide_file = analyze_pdb(pdb_id)
        search_library = pdb_id in KNOWN_BINDERS
        results = run_masif_track(
            peptide_file,
            pdb_id,
            f"data/masif/{pdb_id}",
            EXPECTED_PTMS[pdb_id],
            scaffold_pdbs if search_library else None,
            search_library = search_library
        )
        if search_library:
            report_known_binder(pdb_id, results["hits"])
