"""Assignment of road nodes to pumping stations or outlets.

Three methods are provided.

``capacity`` (default, kappa = 1.0)
    Capacity-constrained transportation problem solved as a linear programme::

        min  sum_ij Q_i d_ij x_ij
        s.t. sum_j x_ij = 1                       for every node i
             sum_i Q_i x_ij <= kappa rho C_j      for every station j
             0 <= x_ij <= 1,   rho = sum_i Q_i / sum_j C_j

    d_ij is the shortest road distance, Q_i the design flow of node i and C_j the
    capacity of station j. Each node is assigned to the station with the largest
    x_ij. Nodes without flow follow the majority of their neighbours, and nodes
    that cannot reach their own station through the same region are moved to the
    adjacent region with the lowest load ratio.
``nearest`` (kappa = inf)
    Each node is assigned to the station nearest along the road network.
``single``
    All nodes are assigned to one station (single outlet).
"""

import networkx as nx
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog


def road_graph(nodes, branches):
    """Undirected road graph weighted by segment length."""
    G = nx.Graph()
    G.add_nodes_from(nodes["Nodes_id"].to_numpy())
    for r in branches.itertuples():
        G.add_edge(r.start_node_id, r.end_node_id, weight=r.Length)
    return G


def distance_matrix(G, node_ids, station_nodes):
    """Shortest road distance from every node to every station (inf if unreachable)."""
    idx = {n: i for i, n in enumerate(node_ids)}
    D = np.full((len(node_ids), len(station_nodes)), np.inf)
    for j, s in enumerate(station_nodes):
        for n, d in nx.single_source_dijkstra_path_length(G, s, weight="weight").items():
            D[idx[n], j] = d
    return D


def solve_capacity_lp(D, Q, cap, kappa, rho):
    """Fractional assignment x (n_nodes x n_stations) of the transportation problem.

    rho is the overall ratio of design flow to capacity (sum Q / sum C over the
    whole catchment).
    """
    n, m = D.shape
    Dk = np.where(np.isfinite(D), D, 1e9)
    A_eq = sp.kron(sp.eye(n), np.ones((1, m)), format="csr")
    A_ub = sp.kron(np.ones((1, n)), sp.eye(m), format="csr").multiply(np.repeat(Q, m)[None, :]).tocsr()
    res = linprog((Q[:, None] * Dk).ravel(), A_ub=A_ub, b_ub=kappa * rho * cap,
                  A_eq=A_eq, b_eq=np.ones(n), bounds=(0, 1), method="highs")
    if res.status != 0:
        raise RuntimeError(f"linear programme failed: {res.message}")
    return res.x.reshape(n, m)


def _fill_zero_flow_nodes(a, zero, G, node_ids, idx, max_iter=20):
    """Give nodes without flow the region held by the majority of their neighbours."""
    for _ in range(max_iter):
        changed = 0
        for i in zero:
            nb = [a[idx[v]] for v in G.neighbors(node_ids[i])]
            if nb:
                b = max(set(nb), key=nb.count)
                if b != a[i]:
                    a[i] = b
                    changed += 1
        if changed == 0:
            break
    return a


def _repair_contiguity(a, G, node_ids, idx, station_nodes, Q, cap, max_iter=200):
    """Move nodes cut off from their own station to the adjacent region with the
    lowest load ratio, until every region is connected to its station."""
    m = len(station_nodes)
    for _ in range(max_iter):
        moved = 0
        for j, s in enumerate(station_nodes):
            members = [node_ids[i] for i in np.where(a == j)[0]]
            if s not in G:
                continue
            comp = nx.node_connected_component(G.subgraph(members + [s]), s)
            for v in members:
                if v in comp:
                    continue
                nb = {a[idx[u]] for u in G.neighbors(v) if a[idx[u]] != j}
                if nb:
                    load_ratio = np.bincount(a, weights=Q, minlength=m) / cap
                    a[idx[v]] = min(nb, key=lambda b: load_ratio[b])
                    moved += 1
        if moved == 0:
            break
    return a


def allocate(nodes, branches, stations, method="capacity", kappa=1.0, single_station=None):
    """Assign every road node to a station.

    Parameters
    ----------
    nodes : DataFrame with Nodes_id, Q_node (from :func:`vsn2.loads.node_loads`)
    branches : DataFrame with start_node_id, end_node_id, Length
    stations : DataFrame with pump_id, node_id, capacity
    method : "capacity", "nearest" or "single"
    kappa : upper limit of each station's share relative to its capacity share
        (method "capacity"); ``inf`` gives the nearest-station assignment
    single_station : pump_id of the outlet for method "single"

    Returns
    -------
    nodes, branches, stations : copies with pump_id (nodes and branches),
        boundary_branch (branches), and Q_assigned, A_assigned, n_nodes and
        load_ratio (stations)
    """
    nodes, branches, stations = nodes.copy(), branches.copy(), stations.copy()
    node_ids = nodes["Nodes_id"].to_numpy()
    pid = stations["pump_id"].to_numpy()

    if method == "single":
        if single_station is None:
            raise ValueError("method 'single' needs single_station")
        nodes["pump_id"] = single_station
    elif method in ("capacity", "nearest"):
        if method == "nearest":
            kappa = np.inf
        G = road_graph(nodes, branches)
        idx = {n: i for i, n in enumerate(node_ids)}
        snodes = stations["node_id"].to_numpy()
        D = distance_matrix(G, node_ids, snodes)
        Q = nodes["Q_node"].to_numpy()
        cap = stations["capacity"].to_numpy(float)
        a = np.argmin(D, axis=1)            # nearest station (unreachable nodes: first station)
        if np.isfinite(kappa):
            solve = np.isfinite(D).any(axis=1) & (Q > 0)
            x = solve_capacity_lp(D[solve], Q[solve], cap, kappa, rho=Q.sum() / cap.sum())
            a[solve] = np.argmax(x, axis=1)
            zero = np.where(~solve & np.isfinite(D).any(axis=1))[0]
            a = _fill_zero_flow_nodes(a, zero, G, node_ids, idx)
            a = _repair_contiguity(a, G, node_ids, idx, snodes, Q, cap)
        nodes["pump_id"] = pid[a]
    else:
        raise ValueError(f"unknown method: {method}")

    load = nodes.groupby("pump_id", as_index=False).agg(
        Q_assigned=("Q_node", "sum"), A_assigned=("A_node", "sum"), n_nodes=("Nodes_id", "count"))
    stations = stations.merge(load, on="pump_id", how="left").fillna(
        {"Q_assigned": 0.0, "A_assigned": 0.0, "n_nodes": 0})
    stations["load_ratio"] = stations["Q_assigned"] / stations["capacity"]

    n2p = dict(zip(nodes["Nodes_id"], nodes["pump_id"]))
    branches["pump_id"] = [n2p.get(s) for s in branches["start_node_id"]]
    branches["boundary_branch"] = [int(n2p.get(s) != n2p.get(e))
                                   for s, e in zip(branches["start_node_id"], branches["end_node_id"])]
    return nodes, branches, stations


def over_share(nodes, stations):
    """Fraction of the design flow exceeding the capacity-proportional share."""
    Q = nodes.groupby("pump_id")["Q_node"].sum()
    rho = nodes["Q_node"].sum() / stations["capacity"].sum()
    excess = sum(max(0.0, Q.get(p, 0.0) - rho * c) for p, c in zip(stations["pump_id"], stations["capacity"]))
    return excess / nodes["Q_node"].sum()
