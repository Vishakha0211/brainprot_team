"""Shared helpers for deck figure generation. Reads the Phase 2/3 export."""
import os
import numpy as np

ACCENT = "#1f6feb"      # our work
MASIF = "#8250df"       # reused from MaSIF
WARN = "#d1242f"        # caveat / failure
AMBER = "#bf8700"
GREY = "#8c959f"
DARK = "#1f2328"

BINDERS = [
    ("MUL1", "MUL1Q969V5_A", 0.699),
    ("RPA70", "RPA70P27694_A", 0.601),
    ("MDM2", "MDM2Q00987_A", 0.407),
    ("S100A4", "S100A4P26447_A", 0.350),
    ("TFB1", "TFB1P32776_A", 0.233),
    ("MDM4", "MDM4O15151_A", 0.201),
    ("HMGB1", "HMGB1P09429_A", 0.112),
    ("S100B", "S100BP04271_A", 0.099),
    ("TAF9", "TAF9Q16594_A", 0.023),
]

TARGET_CENTERS = [583, 48, 475, 412, 3, 347, 567, 85, 122, 318]


def style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "figure.dpi": 200,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
        "savefig.facecolor": "white",
        "font.size": 10,
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#b0b6bd",
        "axes.labelcolor": DARK,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": DARK,
        "xtick.color": "#4a5057",
        "ytick.color": "#4a5057",
        "legend.frameon": False,
    })
    return plt


def read_ply(path):
    """MaSIF .ply reader: returns dict of vertex arrays plus faces, order preserved."""
    with open(path, "rb") as fh:
        raw = fh.read()
    head_end = raw.index(b"end_header\n") + len(b"end_header\n")
    header = raw[:head_end].decode("ascii", "replace").splitlines()
    body = raw[head_end:].decode("ascii", "replace")
    props, n_vert, n_face, elem = [], 0, 0, None
    for line in header:
        p = line.split()
        if not p:
            continue
        if p[0] == "element":
            elem = p[1]
            if elem == "vertex":
                n_vert = int(p[2])
            elif elem == "face":
                n_face = int(p[2])
        elif p[0] == "property" and elem == "vertex" and p[1] != "list":
            props.append(p[-1])
    lines = body.split("\n")
    vals = np.array([[float(x) for x in lines[i].split()] for i in range(n_vert)])
    verts = {name: vals[:, k] for k, name in enumerate(props)}
    faces = np.array([[int(x) for x in lines[n_vert + i].split()[1:4]]
                      for i in range(n_face)], dtype=int)
    verts["_faces"] = faces
    verts["xyz"] = np.column_stack([verts["x"], verts["y"], verts["z"]])
    if "nx" in verts:
        verts["normals"] = np.column_stack([verts["nx"], verts["ny"], verts["nz"]])
    return verts


def mesh_graph(xyz, faces):
    """Edge graph weighted by euclidean edge length, duplicates de-duplicated
    (networkx overwrites duplicate edges; a summing sparse matrix would double
    every interior edge). Same trap masif_surface.py handles."""
    from scipy.sparse import coo_matrix
    e = np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    e = np.vstack([e, e[:, ::-1]])
    key = e[:, 0].astype(np.int64) * (len(xyz) + 1) + e[:, 1]
    _, keep = np.unique(key, return_index=True)
    e = e[keep]
    w = np.linalg.norm(xyz[e[:, 0]] - xyz[e[:, 1]], axis=1)
    return coo_matrix((w, (e[:, 0], e[:, 1])), shape=(len(xyz), len(xyz))).tocsr()


def geodesic_patch(xyz, faces, center, radius=9.0, max_points=100):
    """MaSIF's rule: Dijkstra over mesh edges, closest max_points within radius."""
    from scipy.sparse.csgraph import dijkstra
    d = dijkstra(mesh_graph(xyz, faces), indices=center, limit=radius * 3)
    inside = np.where(d <= radius)[0]
    inside = inside[np.argsort(d[inside])][:max_points]
    return inside, d


def read_pdb_atoms(path):
    """Minimal PDB atom reader: name, resname, chain, resseq, xyz, bfactor, element."""
    names, resn, chain, resi, xyz, bf, elem = [], [], [], [], [], [], []
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            names.append(line[12:16].strip())
            resn.append(line[17:20].strip())
            chain.append(line[21])
            resi.append(int(line[22:26]))
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            try:
                bf.append(float(line[60:66]))
            except ValueError:
                bf.append(0.0)
            e = line[76:78].strip()
            elem.append(e if e else names[-1][:1])
    return dict(name=np.array(names), resname=np.array(resn), chain=np.array(chain),
                resi=np.array(resi), xyz=np.array(xyz), bfactor=np.array(bf),
                element=np.array(elem))


def kabsch(P, Q):
    """Rotation+translation taking P onto Q, and the resulting RMSD."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    t = qc - R @ pc
    moved = (R @ P.T).T + t
    rmsd = float(np.sqrt(((moved - Q) ** 2).sum(1).mean()))
    return R, t, rmsd


def tri_shade(ax, xyz, faces, vals=None, cmap="coolwarm", vmin=None, vmax=None,
              light=np.array([0.3, 0.4, 1.0]), alpha=1.0, edge=None, lw=0.0):
    """Painter's-algorithm triangle surface in a 2D axes (xy projection, z depth)."""
    from matplotlib.collections import PolyCollection
    from matplotlib import colormaps as _cmaps
    plt_get_cmap = _cmaps.get
    from matplotlib.colors import Normalize
    tri = xyz[faces]
    depth = tri[:, :, 2].mean(1)
    order = np.argsort(depth)
    tri, faces_o = tri[order], faces[order]
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    n /= (np.linalg.norm(n, axis=1, keepdims=True) + 1e-9)
    light = light / np.linalg.norm(light)
    shade = 0.55 + 0.45 * np.clip(np.abs(n @ light), 0, 1)
    if vals is None:
        base = np.tile(np.array([0.62, 0.68, 0.76]), (len(tri), 1))
    else:
        fv = vals[faces_o].mean(1)
        norm = Normalize(vmin=np.percentile(vals, 2) if vmin is None else vmin,
                         vmax=np.percentile(vals, 98) if vmax is None else vmax)
        base = plt_get_cmap(cmap)(norm(fv))[:, :3]
    rgb = np.clip(base * shade[:, None], 0, 1)
    pc = PolyCollection(tri[:, :, :2], facecolors=rgb, alpha=alpha,
                        edgecolors=edge if edge else "none", linewidths=lw)
    ax.add_collection(pc)
    ax.set_xlim(xyz[:, 0].min() - 2, xyz[:, 0].max() + 2)
    ax.set_ylim(xyz[:, 1].min() - 2, xyz[:, 1].max() + 2)
    ax.set_aspect("equal")
    ax.axis("off")
    return pc
