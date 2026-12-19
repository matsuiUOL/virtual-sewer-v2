"""Storm inlets and their catchment areas from the computational mesh.

Input files of the 2D model
---------------------------
mesh.dat     first line: number of cells; then 4 lines per cell::

                 me  n_vertex  v1 v2 v3
                 <edge ids>
                 area  x_centroid  y_centroid
                 <auxiliary values>

inf.dat      ``me  inf`` per line; ``inf == 1`` marks road cells
cncheck.dat  ``me  cn_i  cn_j`` per line
"""

from pathlib import Path

import numpy as np
import pandas as pd


def read_mesh_dat(path):
    """Return a DataFrame with columns me, area, x, y, v1, v2, v3."""
    lines = [ln for ln in Path(path).read_text(errors="ignore").splitlines() if ln.strip()]
    n_cell = int(lines[0].split()[0])
    rows = []
    for k in range(n_cell):
        head = lines[1 + 4 * k].split()
        area, x, y = (float(v) for v in lines[3 + 4 * k].split()[:3])
        rows.append((int(head[0]), area, x, y, *(int(v) for v in head[2:5])))
    return pd.DataFrame(rows, columns=["me", "area", "x", "y", "v1", "v2", "v3"])


def read_inf_dat(path):
    """Return a DataFrame with columns me, inf."""
    df = pd.read_csv(path, sep=r"\s+", header=None, names=["me", "inf"])
    df["me"] = df["me"].astype(int)
    return df


def read_cncheck_dat(path):
    """Return a DataFrame with columns me, cn_i, cn_j."""
    return pd.read_csv(path, sep=r"\s+", header=None, names=["me", "cn_i", "cn_j"])


def storm_inlets(mesh, inf, cncheck):
    """One storm inlet at the centroid of every road cell (inf == 1).

    Returns columns sdb_id, me, cn_i, cn_j, sdb_x, sdb_y, inf, v1, v2, v3.
    """
    df = cncheck.merge(mesh, on="me", how="left").merge(inf, on="me", how="left")
    df = df.dropna(subset=["x", "y", "inf"])
    sdb = df[df["inf"] == 1].reset_index(drop=True)
    sdb.insert(0, "sdb_id", np.arange(1, len(sdb) + 1))
    sdb = sdb.rename(columns={"x": "sdb_x", "y": "sdb_y"})
    return sdb[["sdb_id", "me", "cn_i", "cn_j", "sdb_x", "sdb_y", "inf", "v1", "v2", "v3"]]


def nearest(points, targets, chunk=1000):
    """Index of and distance to the nearest target for each point (brute force).

    Ties are resolved by the first target, as with ``numpy.argmin``.
    """
    points = np.asarray(points, float)
    targets = np.asarray(targets, float)
    idx = np.empty(len(points), dtype=int)
    dist = np.empty(len(points))
    for s in range(0, len(points), chunk):
        p = points[s:s + chunk]
        d2 = (p[:, 0:1] - targets[:, 0]) ** 2 + (p[:, 1:2] - targets[:, 1]) ** 2
        k = np.argmin(d2, axis=1)
        idx[s:s + chunk] = k
        dist[s:s + chunk] = np.sqrt(d2[np.arange(len(k)), k])
    return idx, dist


def inlet_catchments(mesh, sdb):
    """Assign every mesh cell to its nearest storm inlet (Voronoi partition).

    Returns the inlets with the catchment area A_sdb (m2) and the number of cells,
    and the cells with the inlet they belong to.
    """
    k, d = nearest(mesh[["x", "y"]].to_numpy(), sdb[["sdb_x", "sdb_y"]].to_numpy())
    cells = mesh.copy()
    cells["nearest_sdb_id"] = sdb["sdb_id"].to_numpy()[k]
    cells["dist_to_sdb"] = d
    catch = (
        cells.groupby("nearest_sdb_id", as_index=False)
        .agg(A_sdb=("area", "sum"), n_mesh=("me", "count"),
             mean_dist=("dist_to_sdb", "mean"), max_dist=("dist_to_sdb", "max"))
        .rename(columns={"nearest_sdb_id": "sdb_id"})
    )
    out = sdb.merge(catch, on="sdb_id", how="left")
    out[["A_sdb", "mean_dist", "max_dist"]] = out[["A_sdb", "mean_dist", "max_dist"]].fillna(0.0)
    out["n_mesh"] = out["n_mesh"].fillna(0).astype(int)
    return out, cells


def read_node_dat(path):
    """Mesh vertices from node.dat (count, then ``id x y`` triplets)."""
    tok = Path(path).read_text().split()
    n = int(tok[0])
    return np.array(tok[1:1 + 3 * n], float).reshape(n, 3)[:, 1:]


def read_mesh_cells(path):
    """Vertex indices (0-based) and areas of the mesh cells from mesh.dat."""
    lines = Path(path).read_text().split("\n")
    n = int(lines[0])
    cells, area = [], np.empty(n)
    for i in range(n):
        v = lines[1 + 4 * i].split()
        k = int(v[1])
        cells.append([int(x) - 1 for x in v[2:2 + k]])
        area[i] = float(lines[3 + 4 * i].split()[0])
    return cells, area


def mesh_components(n_vertex, cells, area):
    """Connected components of the mesh, labelled 0, 1, ... by decreasing area.

    Returns the component of every vertex (-1 if unused) and the boundary
    vertices (those on edges belonging to a single cell).
    """
    parent = list(range(n_vertex))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for c in cells:
        for b in c[1:]:
            ra, rb = find(c[0]), find(b)
            if ra != rb:
                parent[ra] = rb
    root = np.array([find(c[0]) for c in cells])
    order = pd.Series(area).groupby(root).sum().sort_values(ascending=False).index
    label = {r: k for k, r in enumerate(order)}
    vertex_comp = np.full(n_vertex, -1)
    for c, r in zip(cells, root):
        vertex_comp[c] = label[r]

    edges = {}
    for c in cells:
        for a, b in zip(c, c[1:] + c[:1]):
            e = (min(a, b), max(a, b))
            edges[e] = edges.get(e, 0) + 1
    boundary = np.array(sorted({v for e, k in edges.items() if k == 1 for v in e}))
    return vertex_comp, boundary


def virtual_outlet_candidates(nodes, vertex_xy, vertex_comp, boundary, max_dist):
    """Road nodes that may serve as the single virtual outlet (level L0).

    A candidate lies on the largest mesh component (the main land area) within
    ``max_dist`` of that component's boundary (shoreline or river bank). The
    candidates are returned in order of increasing ground elevation, so the first
    row is the lowest node.
    """
    P = nodes[["xcoord", "ycoord"]].to_numpy(float)
    B = vertex_xy[boundary[vertex_comp[boundary] == 0]]
    dist = np.array([np.sqrt(((B - p) ** 2).sum(1)).min() for p in P])
    comp = np.array([vertex_comp[np.argmin(((vertex_xy - p) ** 2).sum(1))] for p in P])
    out = nodes.assign(dist_bnd=dist, comp=comp)
    return out[(out["comp"] == 0) & (out["dist_bnd"] <= max_dist)].sort_values("z")
