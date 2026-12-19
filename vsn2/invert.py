"""Invert elevations of the trunk mains.

The invert at each station is set ``PUMP_DEPTH`` below the ground. Moving
upstream along the SPT (in order of distance from the station), the upstream
invert is the downstream invert plus ``S_MIN`` times the segment length, lowered
if the cover would be less than ``MIN_COVER`` and raised if the depth would
exceed ``MAX_DEPTH``. Where several paths reach a node, the shallower invert is
kept.
"""

import numpy as np

S_MIN = 1.0 / 1000.0
PUMP_DEPTH = 5.0
MAX_DEPTH = 10.0
MIN_COVER = 1.0
MIN_PIPE_M = 0.4     # minimum required depth is MIN_COVER + MIN_PIPE_M


def set_inverts(nodes, branches, stations):
    """Return nodes with required_depth, invert, manhole_depth and invert_flag, and
    branches with invert_up/down, slope_invert, cover_up/down and invert_design_flag."""
    nodes, branches = nodes.copy(), branches.copy()
    z = dict(zip(nodes["Nodes_id"], nodes["z"]))
    tree = branches[branches["is_spt_edge"] == 1]
    base = MIN_COVER + MIN_PIPE_M

    req = {int(n): 0.0 for n in nodes["Nodes_id"]}
    for b in tree.itertuples():
        d = MIN_COVER + float(b.D_design_mm) / 1000.0
        for n in (int(b.up_node), int(b.down_node)):
            req[n] = max(req.get(n, 0.0), d)
    req = {n: max(v, base) for n, v in req.items()}
    nodes["required_depth"] = nodes["Nodes_id"].map(req)

    inv = {}
    is_station = set()
    for n in stations["node_id"].astype(int):
        if n not in z:
            continue
        inv[n] = float(z[n]) - min(max(PUMP_DEPTH, req.get(n, base)), MAX_DEPTH)
        is_station.add(n)

    # the default (unstable) sort is kept so that ties are broken as in the
    # networks used in the paper
    for b in tree.sort_values("dist_to_pump_down").itertuples():
        up, down = int(b.up_node), int(b.down_node)
        if down not in inv:
            continue
        z_up = float(z[up])
        v = inv[down] + S_MIN * float(b.Length)
        v = min(v, z_up - req.get(up, base))      # keep the minimum cover
        v = max(v, z_up - MAX_DEPTH)              # do not exceed the maximum depth
        inv[up] = max(inv[up], v) if up in inv else v

    hit = nodes["Nodes_id"].isin(inv.keys())
    nodes["invert"] = np.nan
    nodes["manhole_depth"] = np.nan
    nodes["invert_flag"] = "none"
    nodes.loc[hit, "invert"] = nodes.loc[hit, "Nodes_id"].map(inv)
    nodes.loc[hit, "manhole_depth"] = nodes.loc[hit, "z"] - nodes.loc[hit, "invert"]
    nodes.loc[hit, "invert_flag"] = ["pump" if n in is_station else "spt" for n in nodes.loc[hit, "Nodes_id"]]

    for c in ("invert_up", "invert_down", "slope_invert", "cover_up", "cover_down"):
        branches[c] = np.nan
    branches["invert_design_flag"] = "non_tree"
    for i, b in tree.iterrows():
        up, down = int(b["up_node"]), int(b["down_node"])
        if up not in inv or down not in inv:
            branches.loc[i, "invert_design_flag"] = "missing_node_invert"
            continue
        D = float(b["D_design_mm"]) / 1000.0
        L = float(b["Length"])
        i_up, i_dn = inv[up], inv[down]
        slope = (i_up - i_dn) / L if L > 0 else np.nan
        c_up, c_dn = z[up] - (i_up + D), z[down] - (i_dn + D)
        if slope < 0:
            flag = "reverse_slope"
        elif slope < S_MIN:
            flag = "mild_slope"
        elif c_up < MIN_COVER or c_dn < MIN_COVER:
            flag = "small_cover"
        elif z[up] - i_up > MAX_DEPTH or z[down] - i_dn > MAX_DEPTH:
            flag = "too_deep"
        else:
            flag = "ok"
        branches.loc[i, ["invert_up", "invert_down", "slope_invert", "cover_up", "cover_down"]] = \
            [i_up, i_dn, slope, c_up, c_dn]
        branches.loc[i, "invert_design_flag"] = flag
    return nodes, branches
