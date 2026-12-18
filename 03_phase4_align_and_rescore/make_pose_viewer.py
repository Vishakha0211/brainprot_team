#!/usr/bin/env python3
"""Build a self-contained HTML viewer for Phase 4 poses — no PyMOL, no install.

Reads a `phase4_align_rescore.py` output folder and writes one .html file with
the coordinates embedded, so it opens by double-clicking. It shows, in one scene:

  * the target peptide (the frame everything else is in);
  * the top-ranked placements, each one toggleable;
  * when a crystal complex is available, the **answer**: the crystal binder moved
    into Phase 4's frame by superposing the crystal peptide on the predicted one
    (the same superposition `phase4_positive_control.py` measures against), plus
    the crystal peptide itself so the superposition can be judged by eye;
  * when `positive_control.json` is present, the placement of the known binder
    that came closest to the crystal mode, whatever its rank.

The only thing fetched from the network is the 3Dmol.js viewer library, from
cdnjs. Everything else is in the file.

usage:
  python make_pose_viewer.py --out-dir ..\\02_phase2_3_surface_and_search\\phase2_3_export\\phase4_out_1YCR \\
                             --export-dir ..\\02_phase2_3_surface_and_search\\phase2_3_export
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

import phase4_positive_control as pc

CDN = "https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.2/3Dmol-min.js"

# Colours for the poses, in rank order.
POSE_COLOURS = ["#2f6fdb", "#17a2a2", "#c9731b", "#8e5bd0", "#cc4b63",
                "#3f8f4f", "#b0872b", "#6b7280", "#d2607f", "#4a8fb0"]


def pdb_lines(path, keep_hydrogens=False):
    """ATOM/HETATM lines of a PDB file, as text, hydrogens optionally dropped."""
    out = []
    with open(path) as f:
        for line in f:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            name = line[12:16].strip()
            if not keep_hydrogens and name.lstrip("0123456789").startswith("H"):
                continue
            out.append(line.rstrip("\n"))
    if not out:
        sys.exit("no atoms read from %s" % path)
    return out


def move(lines, T):
    """Apply a 4x4 transform to PDB lines, keeping every other column."""
    R, t = np.asarray(T)[:3, :3], np.asarray(T)[:3, 3]
    out = []
    for line in lines:
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        y = R @ xyz + t
        out.append(line[:30] + "%8.3f%8.3f%8.3f" % tuple(y) + line[54:])
    return out


def set_chain(lines, chain):
    return [l[:21] + chain + l[22:] for l in lines]


def crystal_in_target_frame(export_dir, target_pdb, reference=None,
                            target_chain=None):
    """The crystal complex moved into Phase 4's frame, or None if unavailable.

    Same two steps as phase4_positive_control.py: match the crystal peptide to
    the predicted peptide by sequence, superpose their CA atoms, apply that
    transform to the whole crystal file.
    """
    ref = reference
    if ref is None:
        refdir = os.path.join(export_dir, "reference")
        files = [f for f in sorted(os.listdir(refdir))
                 if f.lower().endswith(".pdb")] if os.path.isdir(refdir) else []
        if len(files) != 1:
            return None
        ref = os.path.join(refdir, files[0])

    crystal, predicted = pc.read_ca(ref), pc.read_ca(target_pdb)
    if len(predicted) != 1 or len(crystal) < 2:
        return None
    pred_chain = next(iter(predicted))
    tchain = target_chain or min(crystal, key=lambda c: len(crystal[c]))
    others = [c for c in crystal if c != tchain]
    if len(others) != 1:
        return None
    bchain = others[0]

    pairs, how = pc.align_by_sequence(crystal[tchain], predicted[pred_chain])
    T, rmsd = pc.kabsch(
        np.array([crystal[tchain][i][2] for i, _ in pairs]),
        np.array([predicted[pred_chain][j][2] for _, j in pairs]))

    all_lines = pdb_lines(ref)
    binder = move([l for l in all_lines if l[21] == bchain], T)
    peptide = move([l for l in all_lines if l[21] == tchain], T)
    return {"path": ref, "rmsd": rmsd, "how": how,
            "binder": binder, "peptide": peptide,
            "binder_chain": bchain, "target_chain": tchain}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", required=True,
                    help="a phase4_align_rescore.py output folder")
    ap.add_argument("--export-dir", required=True,
                    help="the Phase 2/3 export the run used")
    ap.add_argument("--ranks", type=int, default=5,
                    help="how many top-ranked placements to include")
    ap.add_argument("--reference", default=None,
                    help="crystal complex PDB (default: the one in <export>/reference)")
    ap.add_argument("--html", default=None,
                    help="output file (default <out-dir>/pose_viewer.html)")
    a = ap.parse_args(argv)

    print("MAKING A POSE VIEWER")
    print("=" * 70)
    scene = build_scene(a.out_dir, a.export_dir, a.ranks, a.reference)

    html = render(scene["models"], scene["target_id"], scene["out_dir"],
                  scene["n_ranked"], scene["verdict"])
    path = a.html or os.path.join(scene["out_dir"], "pose_viewer.html")
    with open(path, "w", encoding="utf-8") as f:
        f.write(html)
    size = os.path.getsize(path) / 1e6
    print("\nwrote %s (%.1f MB)" % (path, size))
    print("open it by double-clicking, or:  start \"\" \"%s\"" % path)
    return path


def build_scene(out_dir, export_dir, ranks=5, reference=None):
    """Everything a viewer needs: the models, in display order, plus context.

    Shared by the HTML viewer and the PyMOL session so that both show exactly
    the same scene.
    """
    out_dir = os.path.abspath(out_dir)
    export = os.path.abspath(export_dir)
    work = os.path.join(export, "phase4_inputs")

    report = os.path.join(work, "prepare_report.json")
    if not os.path.isfile(report):
        sys.exit("no %s -- run phase4_prepare_inputs.py for this export first"
                 % report)
    prep = json.load(open(report))
    target_pdb = prep["target"]["pdb"]
    target_id = prep["target"]["structure_id"]

    transforms_path = os.path.join(out_dir, "phase4_transforms.json")
    if not os.path.isfile(transforms_path):
        sys.exit("no %s -- is that a Phase 4 output folder?" % transforms_path)
    poses = json.load(open(transforms_path))
    if not poses:
        sys.exit("%s is empty" % transforms_path)

    with open(os.path.join(work, "binders.csv"), newline="") as f:
        manifest = {r["binder_id"]: r for r in csv.DictReader(f)}

    def binder_pdb(binder_id):
        p = manifest[binder_id]["pdb"]
        return p if os.path.isabs(p) else os.path.join(work, p)

    chosen = list(poses[:ranks])

    # The known binder's closest placement to the crystal mode, if measured.
    control_path = os.path.join(out_dir, "positive_control.json")
    control = None
    if os.path.isfile(control_path):
        control = json.load(open(control_path))
        if control.get("found"):
            want = control["best_by_rmsd"]["rank"]
            if not any(p["rank"] == want for p in chosen):
                extra = next((p for p in poses if p["rank"] == want), None)
                if extra:
                    chosen.append(extra)

    print("target        : %s (%s)" % (target_id, os.path.basename(target_pdb)))
    print("placements    : ranks %s" % ", ".join(str(p["rank"]) for p in chosen))

    models = []
    target_lines = set_chain(pdb_lines(target_pdb), "T")
    models.append({"id": "target", "label": "%s (target peptide)" % target_id,
                   "pdb": "\n".join(target_lines), "style": "target",
                   "colour": "#e0a000", "on": True,
                   "note": "the frame everything else is shown in"})

    atoms_cache = {}
    for i, pose in enumerate(chosen):
        bid = pose["binder_id"]
        if bid not in atoms_cache:
            atoms_cache[bid] = pdb_lines(binder_pdb(bid))
        moved = set_chain(move(atoms_cache[bid],
                               np.array(pose["transformation_binder_to_target"])),
                          "B")
        note = "CNN score %.3f, binder vertex %d, target centre %d" % (
            pose["nn_score"], pose["binder_vertex"], pose["target_center"])
        if control and control.get("found") and \
                pose["rank"] == control["best_by_rmsd"]["rank"]:
            note += " — closest to the crystal mode (%.1f A interface RMSD)" % \
                    control["best_by_rmsd"]["rmsd_interface"]
        models.append({"id": "pose%d" % pose["rank"],
                       "label": "rank %d — %s" % (pose["rank"], bid),
                       "pdb": "\n".join(moved), "style": "binder",
                       "colour": POSE_COLOURS[i % len(POSE_COLOURS)],
                       "on": i == 0, "note": note})

    crystal = crystal_in_target_frame(export, target_pdb, reference)
    if crystal:
        print("crystal answer: %s (peptide fit %.2f A)"
              % (os.path.basename(crystal["path"]), crystal["rmsd"]))
        models.append({
            "id": "answer",
            "label": "crystal binder — THE ANSWER",
            "pdb": "\n".join(set_chain(crystal["binder"], "X")),
            "style": "answer", "colour": "#111111", "on": True,
            "note": "the experimental binder, moved into this frame by "
                    "superposing the crystal peptide on the predicted one"})
        models.append({
            "id": "crystalpep",
            "label": "crystal peptide (superposition check)",
            "pdb": "\n".join(set_chain(crystal["peptide"], "Y")),
            "style": "answer", "colour": "#777777", "on": False,
            "note": "%.2f A CA RMSD against the predicted peptide (%s)"
                    % (crystal["rmsd"], crystal["how"])})
    else:
        print("crystal answer: not available (no single reference PDB found)")

    ranked_csv = os.path.join(out_dir, "phase4_ranked.csv")
    n_ranked = 0
    if os.path.isfile(ranked_csv):
        with open(ranked_csv, newline="") as f:
            n_ranked = max(0, sum(1 for _ in f) - 1)

    return {"models": models, "target_id": target_id, "out_dir": out_dir,
            "export": export, "n_ranked": n_ranked,
            "verdict": control.get("verdict") if control else None,
            "control": control}


def render(models, target_id, out_dir, n_ranked, verdict):
    data = json.dumps(models)
    rows = "\n".join(
        '<label class="row"><input type="checkbox" data-id="%s"%s>'
        '<span class="swatch" style="background:%s"></span>'
        '<span class="txt"><b>%s</b><em>%s</em></span></label>'
        % (m["id"], " checked" if m["on"] else "", m["colour"],
           _esc(m["label"]), _esc(m["note"]))
        for m in models)
    verdict_html = ('<p class="verdict">%s</p>' % _esc(verdict)) if verdict else ""
    return TEMPLATE.replace("__DATA__", data) \
                   .replace("__ROWS__", rows) \
                   .replace("__TARGET__", _esc(target_id)) \
                   .replace("__OUTDIR__", _esc(out_dir)) \
                   .replace("__NRANKED__", str(n_ranked)) \
                   .replace("__VERDICT__", verdict_html) \
                   .replace("__CDN__", CDN)


def _esc(text):
    return (str(text).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Phase 4 poses — __TARGET__</title>
<script src="__CDN__"></script>
<style>
  :root {
    --bg: #ffffff; --panel: #f5f5f3; --ink: #1a1a1a; --muted: #5f5f5f;
    --line: #dcdcd8; --accent: #2f6fdb;
  }
  :root:not([data-theme="light"]) { }
  @media (prefers-color-scheme: dark) {
    :root:not([data-theme="light"]) {
      --bg: #16171a; --panel: #1f2126; --ink: #ececec; --muted: #a6a6a6;
      --line: #333740; --accent: #7aa5f0;
    }
  }
  :root[data-theme="dark"] {
    --bg: #16171a; --panel: #1f2126; --ink: #ececec; --muted: #a6a6a6;
    --line: #333740; --accent: #7aa5f0;
  }
  * { box-sizing: border-box; }
  html, body { margin: 0; height: 100%; }
  body { background: var(--bg); color: var(--ink);
         font: 15px/1.5 ui-sans-serif, system-ui, -apple-system, Segoe UI, Roboto, sans-serif; }
  .wrap { display: grid; grid-template-columns: 340px 1fr; height: 100vh; }
  aside { background: var(--panel); border-right: 1px solid var(--line);
          padding: 18px 16px; overflow-y: auto; }
  h1 { font-size: 17px; margin: 0 0 2px; }
  .sub { color: var(--muted); font-size: 13px; margin: 0 0 14px; }
  .verdict { background: var(--bg); border: 1px solid var(--line);
             border-left: 3px solid var(--accent); padding: 9px 11px;
             font-size: 12.5px; color: var(--muted); margin: 0 0 14px; }
  h2 { font-size: 12px; text-transform: uppercase; letter-spacing: .07em;
       color: var(--muted); margin: 18px 0 8px; }
  .row { display: grid; grid-template-columns: auto auto 1fr; gap: 8px;
         align-items: start; padding: 7px 8px; border-radius: 7px;
         cursor: pointer; }
  .row:hover { background: var(--bg); }
  .swatch { width: 11px; height: 11px; border-radius: 3px; margin-top: 5px; }
  .txt b { display: block; font-weight: 600; font-size: 13.5px; }
  .txt em { display: block; font-style: normal; color: var(--muted);
            font-size: 12px; }
  .btns { display: flex; flex-wrap: wrap; gap: 6px; margin-top: 12px; }
  button { font: inherit; font-size: 12.5px; padding: 6px 11px;
           border: 1px solid var(--line); background: var(--bg);
           color: var(--ink); border-radius: 7px; cursor: pointer; }
  button:hover { border-color: var(--accent); color: var(--accent); }
  .foot { color: var(--muted); font-size: 11.5px; margin-top: 18px;
          border-top: 1px solid var(--line); padding-top: 12px;
          word-break: break-all; }
  #view { position: relative; }
  #gl { position: absolute; inset: 0; }
  @media (max-width: 760px) {
    .wrap { grid-template-columns: 1fr; height: auto; }
    aside { border-right: none; border-bottom: 1px solid var(--line); }
    #view { height: 70vh; }
  }
</style>
</head>
<body>
<div class="wrap">
  <aside>
    <h1>Phase 4 placements</h1>
    <p class="sub">Target __TARGET__ · __NRANKED__ placements recorded</p>
    __VERDICT__
    <h2>Show</h2>
    <div id="rows">__ROWS__</div>
    <div class="btns">
      <button id="all">All on</button>
      <button id="none">All off</button>
      <button id="fit">Recentre</button>
      <button id="spin">Spin</button>
    </div>
    <p class="foot">Drag to rotate, scroll to zoom, right-drag to pan.
    Hydrogens are not shown. From __OUTDIR__</p>
  </aside>
  <div id="view"><div id="gl"></div></div>
</div>
<script>
(function () {
  var MODELS = __DATA__;
  var el = document.getElementById("gl");
  if (!window.$3Dmol) {
    el.innerHTML = '<p style="padding:24px">The 3Dmol viewer library could not '
      + 'be loaded. It comes from cdnjs, so this page needs an internet '
      + 'connection the first time it is opened.</p>';
    return;
  }
  var viewer = $3Dmol.createViewer(el, { backgroundColor: "white" });
  function paint(m) {
    if (m.style === "target") {
      return { cartoon: { color: m.colour, thickness: 0.5 },
               stick: { radius: 0.13, color: m.colour } };
    }
    if (m.style === "answer") {
      return { cartoon: { color: m.colour, opacity: 0.55, thickness: 0.4 } };
    }
    return { cartoon: { color: m.colour } };
  }
  var handles = {};
  MODELS.forEach(function (m) {
    var mdl = viewer.addModel(m.pdb, "pdb");
    mdl.setStyle({}, paint(m));
    handles[m.id] = mdl;
    if (!m.on) { mdl.hide(); }
  });
  viewer.zoomTo();
  viewer.render();

  function toggle(id, on) {
    var mdl = handles[id];
    if (!mdl) { return; }
    if (on) { mdl.show(); } else { mdl.hide(); }
    viewer.render();
  }
  document.querySelectorAll("#rows input").forEach(function (box) {
    box.addEventListener("change", function () {
      toggle(box.dataset.id, box.checked);
    });
  });
  function setAll(on) {
    document.querySelectorAll("#rows input").forEach(function (box) {
      box.checked = on;
      toggle(box.dataset.id, on);
    });
  }
  document.getElementById("all").onclick = function () { setAll(true); };
  document.getElementById("none").onclick = function () { setAll(false); };
  document.getElementById("fit").onclick = function () {
    viewer.zoomTo(); viewer.render();
  };
  var spinning = false;
  document.getElementById("spin").onclick = function () {
    spinning = !spinning;
    viewer.spin(spinning ? "y" : false);
  };
})();
</script>
</body>
</html>
"""


if __name__ == "__main__":
    main()
