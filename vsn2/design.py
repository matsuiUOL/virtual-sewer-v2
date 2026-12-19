"""Trunk mains along the shortest-path tree and pipe diameters.

For each station, the road segments assigned to it form a subgraph. The shortest
path tree (SPT) rooted at the station gives the trunk mains; flow runs from each
node to its predecessor on the shortest path. The design flow of each trunk
segment is the sum of the node flows upstream of it, and its diameter is the
smallest candidate whose full-pipe capacity (Manning, slope ``S_MIN``) is not
less than the design flow. Segments outside the SPT receive a fixed branch
diameter.
"""

import networkx as nx
import numpy as np
import pandas as pd

N_MANNING = 0.013
S_MIN = 1.0 / 1000.0
S_MAX = 1.0 / 50.0
V_MIN = 0.8
V_MAX = 3.0
DIAMETERS_MM = np.array([250, 300, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, 1350,
                         1500, 1650, 1800, 2000, 2200, 2400, 2600, 2800, 3000])


def manning_full_circular(D_m, slope, n=N_MANNING):
    """Full-pipe discharge (m3/s) and velocity (m/s) of a circular pipe."""
    A = np.pi * D_m ** 2 / 4.0
    R = D_m / 4.0
    V = (1.0 / n) * R ** (2.0 / 3.0) * np.sqrt(slope)
    return A * V, V


def choose_diameter(Q_design, slope, diameters_mm=DIAMETERS_MM):
    """Smallest candidate diameter whose full-pipe capacity covers ``Q_design``.

    Returns (D_mm, Q_full, V_full, flag); flag is "ok", "low_velocity",
    "high_velocity" or "exceed_max_diameter".
    """
    slope = min(max(slope, S_MIN), S_MAX)
    for D_mm in diameters_mm:
        Q_full, V_full = manning_full_circular(D_mm / 1000.0, slope)
        if Q_full >= Q_design:
            flag = "low_velocity" if V_full < V_MIN else "high_velocity" if V_full > V_MAX else "ok"
            return D_mm, Q_full, V_full, flag
    D_mm = diameters_mm[-1]
    Q_full, V_full = manning_full_circular(D_mm / 1000.0, slope)
    return D_mm, Q_full, V_full, "exceed_max_diameter"


def _root(G, nodes_sub, nodes, station_node):
    """The station node, or the nearest node of the subgraph if it is not in it."""
    if station_node in G.nodes:
        return station_node, "ok"
    row = nodes[nodes["Nodes_id"] == station_node]
    if row.empty:
        return list(G.nodes)[0], "pump_node_not_found_use_first"
    d2 = ((nodes_sub["xcoord"].to_numpy(float) - float(row.iloc[0]["xcoord"])) ** 2
          + (nodes_sub["ycoord"].to_numpy(float) - float(row.iloc[0]["ycoord"])) ** 2)
    return nodes_sub["Nodes_id"].to_numpy()[np.argmin(d2)], "pump_node_not_in_subgraph_use_nearest"


def design_network(nodes, branches, stations, branch_diameter_mm=250):
    """Build the SPT trunk mains and size them.

    Parameters
    ----------
    nodes : DataFrame with Nodes_id, xcoord, ycoord, Q_node
    branches : DataFrame with Branches_id, start_node_id, end_node_id, Length, pump_id
    stations : DataFrame with pump_id, node_id
    branch_diameter_mm : diameter of segments outside the SPT; it is also the
        smallest candidate diameter for trunk mains

    Returns
    -------
    nodes, branches, summary
        branches gain is_spt_edge, up_node, down_node, dist_to_pump_up/down,
        Q_design, slope_design, D_design_mm, Q_full, V_full, capacity_ratio and
        diameter_flag; nodes gain dist_to_pump, subtree_Q and
        is_reachable_from_pump.
    """
    nodes, branches = nodes.copy(), branches.copy()
    diameters = DIAMETERS_MM[DIAMETERS_MM >= branch_diameter_mm]

    br_cols = {"is_spt_edge": 0, "up_node": np.nan, "down_node": np.nan,
               "dist_to_pump_up": np.nan, "dist_to_pump_down": np.nan, "Q_design": 0.0,
               "slope_design": S_MIN, "D_design_mm": branch_diameter_mm, "Q_full": 0.0,
               "V_full": 0.0, "capacity_ratio": 0.0, "diameter_flag": "non_tree_default"}
    for c, v in br_cols.items():
        branches[c] = v
    nodes["dist_to_pump"] = np.nan
    nodes["subtree_Q"] = 0.0
    nodes["is_reachable_from_pump"] = 0

    node_res, edge_res, summary = {}, {}, []
    for st in stations.itertuples():
        pump_id, pump_node = st.pump_id, st.node_id
        br_sub = branches[branches["pump_id"] == pump_id]
        if br_sub.empty:
            summary.append({"pump_id": pump_id, "pump_node": pump_node, "root_used": np.nan,
                            "n_nodes_sub": 0, "n_edges_sub": 0, "n_spt_edges": 0,
                            "Q_total": 0.0, "status": "no_branch"})
            continue

        ids = set(br_sub["start_node_id"]) | set(br_sub["end_node_id"])
        nd_sub = nodes[nodes["Nodes_id"].isin(ids)]
        G = nx.Graph()
        for n, q in zip(nd_sub["Nodes_id"], nd_sub["Q_node"]):
            G.add_node(n, Q_node=float(q))
        for b in br_sub.itertuples():
            G.add_edge(b.start_node_id, b.end_node_id, weight=float(b.Length),
                       length=float(b.Length), Branches_id=b.Branches_id)

        root, status = _root(G, nd_sub, nodes, pump_node)
        H = G.subgraph(nx.node_connected_component(G, root)).copy()
        dist = nx.single_source_dijkstra_path_length(H, root, weight="weight")
        pred = nx.dijkstra_predecessor_and_distance(H, root, weight="weight")[0]

        # SPT edges; flow runs from a node to its predecessor
        spt = {}
        for n in H.nodes:
            if n == root or not pred.get(n):
                continue
            parent = pred[n][0]
            e = H[n][parent]
            spt[e["Branches_id"]] = (n, parent, dist[n], dist[parent], e["length"])

        # accumulate flow from the most distant node towards the root
        subtree_Q = {n: H.nodes[n]["Q_node"] for n in H.nodes}
        down_of = {up: (bid, down) for bid, (up, down, *_r) in spt.items()}
        branch_Q = {}
        for n in sorted(H.nodes, key=lambda n: dist[n], reverse=True):
            if n in down_of:
                bid, down = down_of[n]
                branch_Q[bid] = subtree_Q[n]
                subtree_Q[down] = subtree_Q.get(down, 0.0) + subtree_Q[n]

        for n in H.nodes:
            node_res[n] = (dist[n], subtree_Q.get(n, 0.0))
        for bid, (up, down, d_up, d_down, _length) in spt.items():
            q = branch_Q.get(bid, 0.0)
            D_mm, Q_full, V_full, flag = choose_diameter(q, S_MIN, diameters)
            cap_ratio = q / Q_full if Q_full > 0 else np.nan
            edge_res[bid] = (1, up, down, d_up, d_down, q, S_MIN, D_mm, Q_full, V_full, cap_ratio, flag)

        summary.append({"pump_id": pump_id, "pump_node": pump_node, "root_used": root,
                        "n_nodes_sub": G.number_of_nodes(), "n_edges_sub": G.number_of_edges(),
                        "n_nodes_reachable": H.number_of_nodes(),
                        "n_edges_reachable": H.number_of_edges(), "n_spt_edges": len(spt),
                        "Q_total": subtree_Q.get(root, 0.0), "status": status})

    # write results back (a node shared by two regions keeps the later station's values)
    hit = nodes["Nodes_id"].isin(node_res.keys())
    nodes.loc[hit, "dist_to_pump"] = nodes.loc[hit, "Nodes_id"].map(lambda n: node_res[n][0])
    nodes.loc[hit, "subtree_Q"] = nodes.loc[hit, "Nodes_id"].map(lambda n: node_res[n][1])
    nodes.loc[hit, "is_reachable_from_pump"] = 1
    hit = branches["Branches_id"].isin(edge_res.keys())
    vals = [edge_res[b] for b in branches.loc[hit, "Branches_id"]]
    for k, c in enumerate(br_cols):
        branches.loc[hit, c] = [v[k] for v in vals]
    return nodes, branches, pd.DataFrame(summary)
