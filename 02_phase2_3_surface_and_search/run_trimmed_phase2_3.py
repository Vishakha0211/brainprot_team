#!/usr/bin/env python3
"""Phases 2-3 on trimmed scaffolds, using Pipeline.py unedited.

Differences from `python Pipeline.py`:
 - esm, biotite and dotenv are replaced by empty placeholders (only Phase 1 uses them);
 - no downloads: the Phase 1 peptide and the trimmed scaffolds are read from disk;
 - masif_site (9 A) is run as well, and its files are added to the export;
 - only 1YCR is run.

usage: run_trimmed_phase2_3.py test|build|export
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

BUILD = ROOT / "phase2_3_build_trimmed"
EXPORT = ROOT / "phase2_3_export_trimmed"
SCAFFOLDS = sorted((ROOT / "source_pdbs_trimmed").glob("*.pdb"))
OLD = ROOT / "phase2_3_export"
BUILD.mkdir(exist_ok=True)
os.chdir(BUILD)                       # Pipeline.py uses paths relative to here
import Pipeline as P


def site_9A(structure_id, directory):
    target = Path(directory) / "04a-precomputation_9A" / "precomputation" / structure_id / "p1_list_indices.npy"
    if not target.is_file():
        P.run_masif_docker([f"python {P.MASIF_SOURCE_DIR}/data_preparation/"
                            f"04-masif_precompute.py masif_site {structure_id}"],
                           directory, "MaSIF 9 A patches")
        P.check_expected_files([target], "MaSIF 9 A patches")


def build(scaffolds):
    inputs = BUILD / "data" / "predicted"
    inputs.mkdir(parents=True, exist_ok=True)
    peptide = inputs / "1YCR_peptide_predicted.pdb"
    if not peptide.exists():
        shutil.copy2(OLD / "phase1_predicted" / peptide.name, peptide)
    if not Path("1YCR_real.pdb").exists():
        shutil.copy2(OLD / "reference" / "1YCR_real.pdb", "1YCR_real.pdb")
    res = P.run_masif_track(peptide, "1YCR", "data/masif/1YCR",
                            P.EXPECTED_PTMS["1YCR"], scaffolds)
    P.report_known_binder("1YCR", res["hits"])
    site_9A("1YCR_A", P.MASIF_OUTPUT_DIR / "1YCR")
    for s in scaffolds:
        sid = P.make_scaffold_ids([s])[0]
        site_9A(f"{sid}_{P.first_chain_of(s)}", P.MASIF_LIBRARY_DIR / sid)
    if res["library"]["failed"]:
        sys.exit("FAILED scaffolds: %r" % res["library"]["failed"])


def export():
    if EXPORT.exists():
        sys.exit("%s exists; refusing to overwrite" % EXPORT)
    P.export_for_phase4(output_dir=str(EXPORT), include_full_precomputation=True)
    rows = list(P.csv.DictReader(open(P.MASIF_LIBRARY_DIR / "library_index.csv")))
    jobs = [("1YCR_A", P.MASIF_OUTPUT_DIR / "1YCR")]
    jobs += [(r["structure_id"], P.MASIF_LIBRARY_DIR / r["scaffold_id"]) for r in rows]
    for sid, d in jobs:
        rel = Path("04a-precomputation_9A") / "precomputation" / sid
        shutil.copytree(d / rel, EXPORT / "data_preparation" / rel)


mode = sys.argv[1]
if mode == "test":
    P.check_docker()
    one = [s for s in SCAFFOLDS if s.stem.startswith("S100B")]
    build(one)
elif mode == "build":
    build(SCAFFOLDS)
elif mode == "export":
    export()
