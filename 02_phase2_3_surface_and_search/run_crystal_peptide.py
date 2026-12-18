#!/usr/bin/env python3
"""The same Phase 2-3 path, but the target is the CRYSTAL p53 peptide.

1YCR chain B replaces the ESMFold prediction. Everything else is unchanged, and
the trimmed scaffold library built earlier is reused rather than rebuilt. The
question: does the scorer still reject the correct placement when the peptide
shape is exactly right?

usage: run_crystal_peptide.py build|export
"""
import os, shutil, sys
from pathlib import Path
from unittest.mock import MagicMock

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
for name in ["dotenv", "biotite", "biotite.structure", "biotite.structure.io",
             "biotite.structure.io.pdbx", "biotite.structure.io.pdb", "esm", "esm.sdk",
             "esm.sdk.forge", "esm.sdk.api", "esm.utils", "esm.utils.structure",
             "esm.utils.structure.input_builder", "esm.models", "esm.models.esmfold2",
             "esm.models.esmfold2.types"]:
    sys.modules[name] = MagicMock()

BUILD = ROOT / "phase2_3_build_trimmed"          # reuse the trimmed library
EXPORT = ROOT / "phase2_3_export_crystalpep"
REF = ROOT / "phase2_3_export_trimmed" / "reference" / "1YCR_real.pdb"
PDB_ID, CHAIN = "1YCRB", "B"
os.chdir(BUILD)
import Pipeline as P

P.KNOWN_BINDERS[PDB_ID] = "MDM2"
P.EXPECTED_PTMS[PDB_ID] = []


def peptide_file():
    out = Path("data/predicted") / f"{PDB_ID}_peptide_predicted.pdb"
    out.parent.mkdir(parents=True, exist_ok=True)
    if not out.exists():
        keep = [l for l in REF.read_text().splitlines()
                if l.startswith("ATOM  ") and l[21] == CHAIN]
        if not keep:
            sys.exit("no chain %s in %s" % (CHAIN, REF))
        out.write_text("\n".join(keep + ["TER", "END"]) + "\n", newline="\n")
    if not Path(f"{PDB_ID}_real.pdb").exists():
        shutil.copy2(REF, f"{PDB_ID}_real.pdb")
    return out


def build():
    if not (P.MASIF_LIBRARY_DIR / "library_index.csv").is_file():
        sys.exit("the trimmed library is missing; run run_trimmed_phase2_3.py build first")
    res = P.run_masif_track(peptide_file(), PDB_ID, f"data/masif/{PDB_ID}",
                            [], None, chain_id=CHAIN)   # None -> reuse the library
    P.report_known_binder(PDB_ID, res["hits"])
    sid = f"{PDB_ID}_{CHAIN}"
    d = P.MASIF_OUTPUT_DIR / PDB_ID
    if not (d / "04a-precomputation_9A" / "precomputation" / sid / "p1_list_indices.npy").is_file():
        P.run_masif_docker([f"python {P.MASIF_SOURCE_DIR}/data_preparation/"
                            f"04-masif_precompute.py masif_site {sid}"], d, "9 A patches")


def export():
    if EXPORT.exists():
        sys.exit("%s exists; refusing to overwrite" % EXPORT)
    P.export_for_phase4(pdb_id=PDB_ID, chain_id=CHAIN, output_dir=str(EXPORT),
                        include_full_precomputation=True)
    rows = list(P.csv.DictReader(open(P.MASIF_LIBRARY_DIR / "library_index.csv")))
    jobs = [(f"{PDB_ID}_{CHAIN}", P.MASIF_OUTPUT_DIR / PDB_ID)]
    jobs += [(r["structure_id"], P.MASIF_LIBRARY_DIR / r["scaffold_id"]) for r in rows]
    for sid, d in jobs:
        rel = Path("04a-precomputation_9A") / "precomputation" / sid
        shutil.copytree(d / rel, EXPORT / "data_preparation" / rel)


{"build": build, "export": export}[sys.argv[1]]()
