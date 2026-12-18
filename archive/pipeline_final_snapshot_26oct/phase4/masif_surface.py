#!/usr/bin/env python3
"""Read MaSIF surface .ply files and rebuild MaSIF's geodesic patch index lists.

WHY THIS FILE EXISTS
--------------------
Phase 4 needs, for every surface vertex, the list of vertices that make up its
patch (MaSIF's `p1_list_indices.npy`).  The Phase 2/3 export deliberately left
those files out ("the large ones ... are left out", phase4_export/README.md), and
they cannot be regenerated here because MaSIF only runs inside the
`pablogainza/masif` Docker image and Docker is not installed on this machine.

They do not have to be taken on faith, though: the lists are a pure function of
the surface mesh, which IS in the export (the .ply files carry vertices *and*
faces).  This module recomputes them with the same algorithm as MaSIF:

  masif-master/source/geometry/compute_polar_coordinates.py
      - build a graph over all mesh edges (both directions), each edge weighted
        by its Euclidean length;
      - single-source Dijkstra from every vertex with a cutoff of `radius`;
      - for each vertex, sort the reached vertices by geodesic distance and keep
        the closest `max_vertices` (the centre itself is first, distance 0).

MaSIF uses networkx + all_pairs_dijkstra_path_length(cutoff=radius); here the
same shortest paths come from scipy.sparse.csgraph.dijkstra(limit=radius), which
is the same algorithm on the same weighted graph.  Only `list_indices` is
reproduced: rho/theta/mask and the patch input features are NOT, because Phase 4
does not use them (it uses the .ply geometry plus the descriptors).

DEFAULT RADIUS: 9 A, 100 VERTICES -- NOT 12 A
---------------------------------------------
MaSIF computes patches twice, and the alignment stage uses the *smaller* one.
In `second_stage_alignment_nn.py` (the script Phase 4 is adapted from) both the
target patch and the binder patches are read with

    subsample_patch_coords(pdb, "p1"/"p2", precomp_dir_9A)

where `precomp_dir_9A` is masif_opts["site"]["masif_precomputation_dir"]
(radius 9.0 A, max_shape_size 100).  `pdl1_benchmark_nn.py`, the single-target
benchmark, does the same.  The 12 A precomputation is what the *descriptor*
network reads; the 3D alignment runs on 9 A patches of at most 100 points.
So the defaults here are radius 9.0 and 100 vertices.

Released under the same Apache 2.0 licence as the MaSIF code it follows.
"""
import argparse
import os
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

# MaSIF: masif_opts["site"]["max_distance"] = 9.0, ["max_shape_size"] = 100
MASIF_SITE_RADIUS = 9.0
MASIF_SITE_MAX_VERTICES = 100
# MaSIF: masif_opts["ppi_search"] -- what the descriptor network uses
MASIF_PPI_SEARCH_RADIUS = 12.0
MASIF_PPI_SEARCH_MAX_VERTICES = 200


# --------------------------------------------------------------------------
# .ply reading
# --------------------------------------------------------------------------
def read_masif_ply(path):
    """Read a MaSIF surface .ply (ascii, written by PyMesh/save_ply.py).

    Returns a dict with 'vertices' (n,3), 'faces' (m,3), 'normals' (n,3) and
    every other per-vertex scalar property found in the file (charge, hbond,
    hphob, iface, ...).  Vertex order is the file order, which is what the
    descriptor rows and the patch indices refer to.

    Written here rather than delegated to Open3D so that nothing silently
    reorders or drops vertices, and so the faces (needed for the geodesic
    graph) come back too.
    """
    with open(path, "rb") as f:
        raw_header = []
        while True:
            line = f.readline()
            if not line:
                raise ValueError("%s: no end_header" % path)
            text = line.decode("ascii", "replace").strip()
            raw_header.append(text)
            if text == "end_header":
                break
        body = f.read()

    if not raw_header or raw_header[0] != "ply":
        raise ValueError("%s: not a ply file" % path)
    fmt = next((h.split()[1] for h in raw_header if h.startswith("format")), None)
    if fmt != "ascii":
        raise ValueError("%s: only ascii ply is supported (found %r)" % (path, fmt))

    # Parse the element/property structure.
    elements = []          # list of (name, count, [property names])
    for text in raw_header:
        parts = text.split()
        if not parts:
            continue
        if parts[0] == "element":
            elements.append((parts[1], int(parts[2]), []))
        elif parts[0] == "property" and elements:
            elements[-1][2].append(parts[-1])

    tokens = body.split()
    pos = 0
    data = {}
    for name, count, props in elements:
        if name == "vertex":
            k = len(props)
            need = count * k
            block = np.array(tokens[pos:pos + need], dtype=np.float64).reshape(count, k)
            pos += need
            data["vertex"] = {prop: block[:, i] for i, prop in enumerate(props)}
        elif name == "face":
            faces = []
            for _ in range(count):
                n = int(tokens[pos]); pos += 1
                faces.append([int(v) for v in tokens[pos:pos + n]])
                pos += n
            data["face"] = faces
        else:
            # Unknown element: skip its rows assuming one value per property.
            pos += count * len(props)

    if "vertex" not in data:
        raise ValueError("%s: no vertex element" % path)
    v = data["vertex"]
    for axis in ("x", "y", "z"):
        if axis not in v:
            raise ValueError("%s: vertex property %s missing" % (path, axis))

    out = {"vertices": np.stack([v["x"], v["y"], v["z"]], axis=1)}
    if all(k in v for k in ("nx", "ny", "nz")):
        out["normals"] = np.stack([v["nx"], v["ny"], v["nz"]], axis=1)
    else:
        out["normals"] = None
    for prop, values in v.items():
        if prop not in ("x", "y", "z", "nx", "ny", "nz"):
            out[prop] = values

    faces = data.get("face", [])
    triangles = [f for f in faces if len(f) == 3]
    if len(triangles) != len(faces):
        # Fan-triangulate any polygon with more than 3 corners.
        triangles = []
        for f in faces:
            for i in range(1, len(f) - 1):
                triangles.append([f[0], f[i], f[i + 1]])
    out["faces"] = np.asarray(triangles, dtype=np.int64).reshape(-1, 3)
    return out


# --------------------------------------------------------------------------
# geodesic patch index lists
# --------------------------------------------------------------------------
def mesh_edge_graph(vertices, faces):
    """Undirected weighted graph over all mesh edges, Euclidean edge lengths.

    Identical to the edge construction in compute_polar_coordinates(): every
    face contributes its three edges in both directions.
    """
    f = np.asarray(faces, dtype=np.int64)
    if f.size == 0:
        raise ValueError("the surface has no faces, so no geodesic graph can be "
                         "built -- is this a MaSIF .ply?")
    rowi = np.concatenate([f[:, 0], f[:, 0], f[:, 1], f[:, 1], f[:, 2], f[:, 2]])
    rowj = np.concatenate([f[:, 1], f[:, 2], f[:, 0], f[:, 2], f[:, 0], f[:, 1]])
    # An interior edge belongs to two faces, so (i, j) appears more than once.
    # coo_matrix SUMS duplicate entries, which would double those edge weights
    # and shrink every patch; networkx's add_weighted_edges_from (what MaSIF
    # uses) overwrites instead. Keep one entry per ordered pair.
    keep = np.unique(rowi.astype(np.int64) * len(vertices) + rowj.astype(np.int64),
                     return_index=True)[1]
    rowi, rowj = rowi[keep], rowj[keep]
    w = np.linalg.norm(vertices[rowi] - vertices[rowj], axis=1)
    n = len(vertices)
    return coo_matrix((w, (rowi, rowj)), shape=(n, n)).tocsr()


def compute_patch_indices(vertices, faces, radius=MASIF_SITE_RADIUS,
                          max_vertices=MASIF_SITE_MAX_VERTICES,
                          chunk=512, progress=None):
    """MaSIF's `list_indices`: for each vertex, its patch members.

    Returns an object array of length n; entry i is an int array of the vertices
    within `radius` geodesic distance of vertex i, nearest first, truncated to
    `max_vertices`.  Entry i always starts with i itself.
    """
    vertices = np.asarray(vertices, dtype=np.float64)
    graph = mesh_edge_graph(vertices, faces)
    n = len(vertices)
    out = np.empty(n, dtype=object)

    for start in range(0, n, chunk):
        stop = min(start + chunk, n)
        sources = np.arange(start, stop)
        # limit=radius -> anything farther comes back as inf, exactly like
        # networkx's cutoff=radius in MaSIF.
        dist = dijkstra(graph, directed=False, indices=sources, limit=radius)
        for row, src in enumerate(sources):
            d = dist[row]
            reached = np.flatnonzero(np.isfinite(d))
            order = np.argsort(d[reached], kind="stable")
            out[src] = reached[order][:max_vertices].astype(np.int64)
        if progress:
            progress(stop, n)
    return out


def check_graph_weights(vertices, faces, n_samples=200):
    """The geodesic distance between two vertices joined by an edge must not
    exceed that edge's length.  Catches a graph whose duplicate edges were
    summed instead of overwritten (which silently halves every patch).
    """
    graph = mesh_edge_graph(np.asarray(vertices, dtype=np.float64), faces)
    g = graph.tocoo()
    rng = np.random.default_rng(0)
    pick = rng.choice(len(g.row), size=min(n_samples, len(g.row)), replace=False)
    sources = np.unique(g.row[pick])
    dist = dijkstra(graph, directed=False, indices=sources)
    row_of = {s: k for k, s in enumerate(sources)}
    worst = 0.0
    for k in pick:
        i, j = int(g.row[k]), int(g.col[k])
        if i not in row_of:
            continue
        straight = float(np.linalg.norm(vertices[i] - vertices[j]))
        worst = max(worst, dist[row_of[i], j] - straight)
    return worst


def check_patch_indices(indices, vertices, faces, radius):
    """Sanity checks on a freshly computed set of patch lists."""
    n = len(vertices)
    problems = []
    slack = check_graph_weights(vertices, faces)
    if slack > 1e-6:
        problems.append("the geodesic graph is wrong: a one-edge hop measures "
                        "%.3f A more than the edge itself" % slack)
    sizes = np.array([len(x) for x in indices])
    if len(indices) != n:
        problems.append("one patch per vertex expected, got %d for %d vertices"
                        % (len(indices), n))
    centre_first = sum(1 for i, x in enumerate(indices) if len(x) and x[0] == i)
    if centre_first != n:
        problems.append("%d patches do not start with their own centre"
                        % (n - centre_first))
    if sizes.min() < 3:
        problems.append("%d patches have fewer than 3 vertices (isolated mesh "
                        "pieces); smallest is %d"
                        % (int((sizes < 3).sum()), int(sizes.min())))
    # Patch members must be within the Euclidean radius too (geodesic >= straight line).
    rng = np.random.default_rng(0)
    for i in rng.choice(n, size=min(50, n), replace=False):
        idx = indices[i]
        far = np.linalg.norm(vertices[idx] - vertices[i], axis=1).max()
        if far > radius + 1e-6:
            problems.append("patch %d has a member %.2f A away in a straight "
                            "line, beyond the %.1f A geodesic radius"
                            % (i, far, radius))
            break
    return {"n_patches": len(indices), "size_min": int(sizes.min()),
            "size_median": float(np.median(sizes)), "size_max": int(sizes.max()),
            "problems": problems}


def patch_indices_for_ply(ply_path, out_path, radius=MASIF_SITE_RADIUS,
                          max_vertices=MASIF_SITE_MAX_VERTICES, verbose=True):
    """Compute and save the patch lists for one surface; skip if up to date."""
    if (os.path.isfile(out_path)
            and os.path.getmtime(out_path) >= os.path.getmtime(ply_path)):
        if verbose:
            print("  %s: already there" % os.path.basename(out_path))
        return np.load(out_path, allow_pickle=True)

    surf = read_masif_ply(ply_path)
    n = len(surf["vertices"])
    if verbose:
        print("  %s: %d vertices, %d faces -> %.1f A / %d-point patches"
              % (os.path.basename(ply_path), n, len(surf["faces"]),
                 radius, max_vertices))

    def progress(done, total):
        if verbose and total > 2000:
            sys.stdout.write("\r    %d/%d vertices" % (done, total))
            sys.stdout.flush()

    indices = compute_patch_indices(surf["vertices"], surf["faces"],
                                    radius=radius, max_vertices=max_vertices,
                                    progress=progress)
    if verbose and n > 2000:
        sys.stdout.write("\r" + " " * 40 + "\r")

    report = check_patch_indices(indices, surf["vertices"], surf["faces"], radius)
    if report["problems"]:
        print("  WARNING for %s:" % os.path.basename(ply_path))
        for p in report["problems"]:
            print("    - " + p)
    if verbose:
        print("    patch sizes: min %d, median %.0f, max %d"
              % (report["size_min"], report["size_median"], report["size_max"]))

    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    np.save(out_path, indices, allow_pickle=True)
    return indices


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ply", nargs="+", help="MaSIF surface .ply file(s)")
    ap.add_argument("--out-dir", required=True,
                    help="where to write <ID>_list_indices.npy")
    ap.add_argument("--radius", type=float, default=MASIF_SITE_RADIUS)
    ap.add_argument("--max-vertices", type=int, default=MASIF_SITE_MAX_VERTICES)
    a = ap.parse_args(argv)

    os.makedirs(a.out_dir, exist_ok=True)
    for ply in a.ply:
        stem = os.path.splitext(os.path.basename(ply))[0]
        patch_indices_for_ply(ply,
                              os.path.join(a.out_dir, stem + "_list_indices.npy"),
                              a.radius, a.max_vertices)
    return 0


if __name__ == "__main__":
    sys.exit(main())
