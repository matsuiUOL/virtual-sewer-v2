"""Input files of the 1D-2D model: manhole.dat, conduit.dat and pump.dat."""

from collections import defaultdict

import numpy as np
import pandas as pd

MANNING_N = 0.013
MANHOLE_AREA = 0.9          # cross-sectional area of a manhole (m2)
DEFAULT_COVER = 1.0
DEFAULT_DEPTH = 1.4         # depth used when no pipe sets a larger one

MANHOLE_HEADER = "      id     inf    ngrp        x_mh        y_mh      bs_mh       area        num    isw_mh"
CONDUIT_HEADER = ("     No.     inf    igrp     shp    idd1    idd2        rn         slp         bsup"
                  "         bsdw       mhup    mhdw     ipt      x_sw         y_sw")


def _direction(b):
    """(upstream, downstream) node of a segment: SPT direction or start -> end."""
    if int(b.is_spt_edge) == 1 and not pd.isna(b.up_node) and not pd.isna(b.down_node):
        return int(b.up_node), int(b.down_node)
    return int(b.start_node_id), int(b.end_node_id)


def build_model_tables(nodes, branches, spt_only=False):
    """Manhole and conduit tables in the order written to the .dat files.

    Manholes are the road nodes used by at least one conduit, renumbered from 1
    in order of Nodes_id. Nodes without an invert (outside the SPT) are placed
    ``DEFAULT_COVER`` plus the largest connected diameter below the ground.
    With ``spt_only`` the segments outside the SPT are dropped.
    """
    if spt_only:
        branches = branches[(branches["is_spt_edge"].astype(int) == 1)
                            & branches["up_node"].notna() & branches["down_node"].notna()]
    branches = branches.reset_index(drop=True)

    used = set(branches["start_node_id"].astype(int)) | set(branches["end_node_id"].astype(int))
    mh = nodes[nodes["Nodes_id"].astype(int).isin(used)].sort_values("Nodes_id").reset_index(drop=True)
    mh["mh_id"] = np.arange(1, len(mh) + 1)
    to_mh = dict(zip(mh["Nodes_id"].astype(int), mh["mh_id"]))

    req = defaultdict(lambda: DEFAULT_DEPTH)
    for b in branches.itertuples():
        d = DEFAULT_COVER + float(b.D_design_mm) / 1000.0
        for n in (int(b.start_node_id), int(b.end_node_id)):
            req[n] = max(req[n], d)
    mh["bs_mh"] = [inv if not pd.isna(inv) else z - req[int(n)]
                   for n, z, inv in zip(mh["Nodes_id"], mh["z"], mh["invert"])]
    bs = dict(zip(mh["Nodes_id"].astype(int), mh["bs_mh"]))
    xy = dict(zip(mh["Nodes_id"].astype(int), zip(mh["xcoord"], mh["ycoord"])))

    rows = []
    for no, b in enumerate(branches.itertuples(), start=1):
        up, dn = _direction(b)
        L = float(b.Length)
        rows.append({"no": no, "D_mm": int(round(float(b.D_design_mm))),
                     "slp": (bs[up] - bs[dn]) / L if L > 0 else 0.0,
                     "bsup": float(bs[up]), "bsdw": float(bs[dn]),
                     "mhup": to_mh[up], "mhdw": to_mh[dn],
                     "x1": float(xy[up][0]), "y1": float(xy[up][1]),
                     "x2": float(xy[dn][0]), "y2": float(xy[dn][1])})
    conduits = pd.DataFrame(rows)

    conn = defaultdict(list)
    for r in conduits.itertuples():
        conn[r.mhup].append(r.no)
        conn[r.mhdw].append(r.no)
    mh["conduits"] = [sorted(conn[i]) for i in mh["mh_id"]]
    return mh, conduits


def write_manhole_dat(mh, path):
    with open(path, "w") as f:
        f.write(f"{len(mh)}\n{MANHOLE_HEADER}\n")
        for r in mh.itertuples():
            line = (f"{int(r.mh_id):8d}{1:8d}{1:8d}{float(r.xcoord):12.1f}{float(r.ycoord):12.1f}"
                    f"{float(r.bs_mh):11.3f}{MANHOLE_AREA:10.1f}{len(r.conduits):11d}")
            f.write(line + "".join(f"{c:8d}" for c in r.conduits) + "\n")


def write_conduit_dat(conduits, path):
    with open(path, "w") as f:
        f.write(f"{len(conduits)}\n{CONDUIT_HEADER}\n")
        for r in conduits.itertuples():
            f.write(f"{r.no:8d}{1:8d}{1:8d}{2:8d}{r.D_mm:8d}{r.D_mm:8d}{MANNING_N:10.3f}"
                    f"{r.slp:12.6f}{r.bsup:13.3f}{r.bsdw:13.3f}{r.mhup:11d}{r.mhdw:8d}{2:8d}"
                    f"{r.x1:11.1f}{r.y1:13.1f}{r.x2:11.1f}{r.y2:13.1f}\n")


def write_pump_dat(stations, mh, path, capacity="actual", free_outfalls=None, total_capacity=None):
    """Write pump.dat (one line per station: manhole, capacity, flag, name).

    capacity
        "actual"  : capacity of each station
        "equal"   : total capacity split equally among the stations
        "total"   : total capacity given to every station (e.g. a single outlet
                    carrying the capacity of all stations)
        "free"    : unlimited outflow (capacity -9999, flag 0)
        float     : the given capacity for every station
    total_capacity : capacity used by "total" (default: sum over ``stations``)
    free_outfalls : optional DataFrame (node_id[, name]) of gravity outfalls,
        written as unlimited outflow (capacity -9999, flag 0)
    """
    to_mh = dict(zip(mh["Nodes_id"].astype(int), mh["mh_id"]))
    st = stations.copy()
    if capacity == "total":
        st["capacity"] = float(total_capacity if total_capacity is not None else st["capacity"].sum())
    elif capacity == "equal":
        st["capacity"] = st["capacity"].sum() / len(st)
    elif capacity == "free":
        st["capacity"] = -9999.0
    elif capacity != "actual":
        st["capacity"] = float(capacity)
    st["flag"] = (st["capacity"] > 0).astype(int)
    if free_outfalls is not None and len(free_outfalls):
        fo = free_outfalls.copy()
        fo["capacity"], fo["flag"] = -9999.0, 0
        st = pd.concat([st, fo], ignore_index=True)
    if "name" not in st.columns:
        st["name"] = None
    st["name"] = [n if isinstance(n, str) and n else f"station_{i + 1}" for i, n in enumerate(st["name"])]
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"{len(st):12d}\n")
        for r in st.itertuples():
            f.write(f"{to_mh[int(r.node_id)]:6d}{float(r.capacity):10.2f}{int(r.flag):4d}    {r.name}\n")
