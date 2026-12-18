#!/usr/bin/env python3
"""Prepare 1YCR as a chain pair, with MaSIF's own stock scripts.

Runs the equivalent of MaSIF's data_prepare_one.sh on the crystal complex as
"1YCR_B_A" (p1 = the p53 peptide, chain B; p2 = MDM2, chain A), which is what
produces p1_sc_labels.npy and real p1_iface_labels.npy. Those give MaSIF's own
target-centre rule in place of the Phase 3 heuristic.

Nothing of Pipeline.py's custom chemistry is involved: these are the upstream
scripts the Docker image carries.

usage: run_chainpair.py prep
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

BUILD = ROOT / "phase2_3_build_chainpair"
REF = ROOT / "phase2_3_export_trimmed" / "reference" / "1YCR_real.pdb"
PAIR = "1YCR_B_A"
BUILD.mkdir(exist_ok=True)
os.chdir(BUILD)
import Pipeline as P

raw = BUILD / "00-raw_pdbs"
raw.mkdir(exist_ok=True)
(raw / "1YCR.pdb").write_text(
    "\n".join([l for l in REF.read_text().splitlines()
               if l.startswith("ATOM  ") and l[21] in "AB"] + ["TER", "END"]) + "\n",
    newline="\n")
P.write_text_file(BUILD / f"{P.MASIF_PARAMS_MODULE}.py", P.CUSTOM_PARAMS_TEXT)

SRC = P.MASIF_SOURCE_DIR
P.run_masif_docker(
    [f"python {SRC}/data_preparation/01-pdb_extract_and_triangulate.py 1YCR_B",
     f"python {SRC}/data_preparation/01-pdb_extract_and_triangulate.py 1YCR_A",
     f"python {SRC}/data_preparation/04-masif_precompute.py masif_ppi_search {PAIR}",
     f"python {SRC}/data_preparation/04-masif_precompute.py masif_site {PAIR}",
     f"python {SRC}/masif_ppi_search/masif_ppi_search_comp_desc.py "
     f"{P.MASIF_PARAMS_MODULE} {PAIR}"],
    BUILD, "MaSIF chain-pair preparation")

import numpy as np
d12 = BUILD / "04b-precomputation_12A" / "precomputation" / PAIR
d9 = BUILD / "04a-precomputation_9A" / "precomputation" / PAIR
P.check_expected_files([d12 / "p1_sc_labels.npy", d12 / "p1_iface_labels.npy",
                        d9 / "p1_list_indices.npy",
                        BUILD / "descriptors" / PAIR / "p1_desc_flipped.npy"],
                       "chain pair")
sc = np.load(d12 / "p1_sc_labels.npy")
iface = np.load(d12 / "p1_iface_labels.npy")
med = np.median(np.nan_to_num(sc[0]), axis=1)
print("sc_labels", sc.shape, "iface sum", float(iface.sum()), "of", len(iface))
print("MaSIF centre rule (argmax median sc):", int(np.argmax(med)),
      "median sc there %.3f" % med.max())
