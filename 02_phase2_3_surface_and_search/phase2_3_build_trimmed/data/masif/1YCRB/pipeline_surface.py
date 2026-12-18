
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

        file.write("\n".join(kept) + "\n")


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

        file.write("\n".join(pqr_lines) + "\n")

    print("PQR patched for PTM residues: %s" % summary)

    run_program([apbs_bin, filename_base + ".in"], directory, "apbs")

    with open(tmp_file_base + ".csv", "w") as file:

        for vertex in vertices:

            file.write("%s,%s,%s\n" % (vertex[0], vertex[1], vertex[2]))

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
