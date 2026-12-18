#!/usr/bin/env python3
"""Assemble a small Phase 4 export around the chain-pair target.

The target is MaSIF's own 1YCR_B surface and descriptors (from the 1YCR_B_A
pair), with its real p1_list_indices.npy, p1_sc_labels.npy and
p1_iface_labels.npy. The binders are the trimmed library already built, linked
by path rather than copied, and their patch index lists are reused.

The centre is MaSIF's own rule: argmax of the median shape-complementarity
label, as in second_stage_alignment_nn.py.
"""
import csv, json, shutil, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "phase2_3_build_chainpair"
TRIM = ROOT / "phase2_3_export_trimmed"
OUT = ROOT / "phase2_3_export_chainpair"
PAIR, TID = "1YCR_B_A", "1YCR_B"
if OUT.exists():
    sys.exit("%s exists; refusing to overwrite" % OUT)

prep = OUT / "data_preparation"
(prep / "01-benchmark_surfaces").mkdir(parents=True)
(prep / "01-benchmark_pdbs").mkdir(parents=True)
(prep / "descriptors" / TID).mkdir(parents=True)
(OUT / "reference").mkdir()
work = OUT / "phase4_inputs"
(work / "patch_indices").mkdir(parents=True)

shutil.copy2(BUILD / "01-benchmark_surfaces" / (TID + ".ply"), prep / "01-benchmark_surfaces")
shutil.copy2(BUILD / "01-benchmark_pdbs" / (TID + ".pdb"), prep / "01-benchmark_pdbs")
for name in ("p1_desc_flipped.npy", "p1_desc_straight.npy"):
    shutil.copy2(BUILD / "descriptors" / PAIR / name, prep / "descriptors" / TID / name)
shutil.copy2(TRIM / "reference" / "1YCR_real.pdb", OUT / "reference")

d12 = BUILD / "04b-precomputation_12A" / "precomputation" / PAIR
d9 = BUILD / "04a-precomputation_9A" / "precomputation" / PAIR
for src, rel in [(d12, "04b-precomputation_12A"), (d9, "04a-precomputation_9A")]:
    dst = prep / rel / "precomputation" / TID
    dst.mkdir(parents=True)
    for f in src.glob("p1_*"):
        shutil.copy2(f, dst)
# MaSIF's own list_indices for the target -- not ours
shutil.copy2(d9 / "p1_list_indices.npy", work / "patch_indices" / (TID + "_list_indices.npy"))

rows, checks = [], []
for r in csv.DictReader(open(TRIM / "phase4_inputs" / "binders.csv")):
    bid = r["binder_id"]
    for sub, name in [("01-benchmark_surfaces", bid + ".ply"),
                      ("01-benchmark_pdbs", bid + ".pdb")]:
        shutil.copy2(TRIM / "data_preparation" / sub / name, prep / sub / name)
    (prep / "descriptors" / bid).mkdir()
    shutil.copy2(TRIM / "data_preparation" / "descriptors" / bid / "p1_desc_straight.npy",
                 prep / "descriptors" / bid)
    shutil.copy2(TRIM / "phase4_inputs" / "patch_indices" / (bid + "_list_indices.npy"),
                 work / "patch_indices")
    rel = lambda p: str(Path(p).relative_to(work.parent).as_posix()).replace("data_", "../data_")
    rows.append({"binder_id": bid,
                 "ply": "../data_preparation/01-benchmark_surfaces/%s.ply" % bid,
                 "desc": "../data_preparation/descriptors/%s/p1_desc_straight.npy" % bid,
                 "indices": "patch_indices/%s_list_indices.npy" % bid,
                 "pdb": "../data_preparation/01-benchmark_pdbs/%s.pdb" % bid})
    checks.append({"binder_id": bid})
with open(work / "binders.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["binder_id", "ply", "desc", "indices", "pdb"])
    w.writeheader(); w.writerows(rows)

sc = np.load(d12 / "p1_sc_labels.npy")
centre = int(np.argmax(np.median(np.nan_to_num(sc[0]), axis=1)))
iface = np.load(d12 / "p1_iface_labels.npy")
(work / "target_centers.txt").write_text("%d\n" % centre, newline="\n")
json.dump({"target": {"structure_id": TID, "n_vertices": int(len(iface)),
                      "ply": str(prep / "01-benchmark_surfaces" / (TID + ".ply")),
                      "pdb": str(prep / "01-benchmark_pdbs" / (TID + ".pdb")),
                      "desc_flipped": str(prep / "descriptors" / TID / "p1_desc_flipped.npy"),
                      "indices": str(work / "patch_indices" / (TID + "_list_indices.npy"))},
           "binders": checks,
           "alignment_patches": {"radius": 9.0, "max_vertices": 100,
                                 "source": "MaSIF's own p1_list_indices.npy "
                                           "(04a-precomputation_9A)"},
           "centers": {"mode": "masif-sc-labels", "vertices": [centre],
                       "how": "MaSIF's own rule: argmax of the median "
                              "shape-complementarity label of the chain pair"},
           "iface_note": None,
           "manifest": str(work / "binders.csv"),
           "centers_file": str(work / "target_centers.txt")},
          open(work / "prepare_report.json", "w"), indent=1)
print("centre %d | iface vertices %d of %d | target %s" % (centre, int(iface.sum()),
                                                           len(iface), TID))
