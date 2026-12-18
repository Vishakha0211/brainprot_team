#!/usr/bin/env python3
"""Cut each AlphaFold scaffold down to its structured core.

MDM2: residues 25-109 (its p53-binding domain).
Others: the longest unbroken run of residues with pLDDT >= 70.
pLDDT is AlphaFold's own confidence score; it sits in the B-factor column.
Coordinates and residue numbers are left unchanged. Refuses to overwrite.

usage: python trim_scaffolds.py --src phase2_3_export/source_pdbs --out source_pdbs_trimmed
"""
import argparse, csv, sys
from pathlib import Path

FIXED = {"MDM2_Q00987": (25, 109)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--plddt", type=float, default=70.0)
    a = ap.parse_args()
    out = Path(a.out)
    if out.exists():
        sys.exit("%s already exists; refusing to overwrite" % out)
    rows, files = [], {}
    for path in sorted(Path(a.src).glob("*.pdb")):
        lines = path.read_text().splitlines()
        atoms = [l for l in lines if l.startswith("ATOM  ")]
        conf = {int(l[22:26]): float(l[60:66]) for l in atoms if l[12:16].strip() == "CA"}
        if len({l[21] for l in atoms}) != 1:
            sys.exit("%s: expected exactly one chain" % path.name)
        resids = sorted(conf)
        runs, run = [], []
        for r in resids:
            if run and (conf[r] < a.plddt or r != run[-1] + 1):
                runs.append(run); run = []
            if conf[r] >= a.plddt:
                run.append(r)
        if run:
            runs.append(run)
        runs.sort(key=len, reverse=True)
        if path.stem in FIXED:
            lo, hi = FIXED[path.stem]
            keep, rule = [r for r in resids if lo <= r <= hi], "fixed %d-%d" % (lo, hi)
        else:
            if not runs:
                sys.exit("%s: nothing above the cutoff" % path.name)
            keep, rule = runs[0], "longest run pLDDT>=%g" % a.plddt
        kset = set(keep)
        files[path.name] = [l for l in atoms if int(l[22:26]) in kset] + ["TER", "END"]
        rows.append({"scaffold": path.stem, "total": len(resids), "kept": len(keep),
                     "lost": len(resids) - len(keep), "range": "%d-%d" % (keep[0], keep[-1]),
                     "mean_plddt_kept": "%.1f" % (sum(conf[r] for r in keep) / len(keep)),
                     "rule": rule,
                     "all_confident_runs": " ".join("%d-%d" % (r[0], r[-1])
                                                    for r in sorted(runs) if len(r) >= 10)})
    out.mkdir()
    for name, content in files.items():
        (out / name).write_text("\n".join(content) + "\n", newline="\n")
    with open(out / "trim_table.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for r in rows:
        print("%-14s %4d total  kept %4d  lost %4d  %-9s pLDDT %s  | runs: %s" % (
            r["scaffold"], r["total"], r["kept"], r["lost"], r["range"], r["mean_plddt_kept"], r["all_confident_runs"]))


main()
