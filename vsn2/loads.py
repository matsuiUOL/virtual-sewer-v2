"""Design flow of each storm inlet and its aggregation at road nodes."""

from .preprocess import nearest

C_RUNOFF = 0.7      # runoff coefficient of the rational method
I_MM_HR = 50.0      # design rainfall intensity (mm/h)


def node_loads(nodes, sdb, c_runoff=C_RUNOFF, i_mm_hr=I_MM_HR):
    """Rational-method design flow gathered at the nearest road node.

    Q_sdb = C I A / 360 (m3/s; I in mm/h, A in ha) for each inlet. Each inlet is
    attached to the nearest road node (straight-line distance) and the flows are
    summed per node.

    Returns
    -------
    nodes : copy of ``nodes`` with Q_node, A_node and n_sdb
    sdb   : copy of ``sdb`` with A_ha, Q_sdb, nearest_node and dist_to_node
    """
    sdb = sdb.copy()
    sdb["A_ha"] = sdb["A_sdb"] / 1e4
    sdb["Q_sdb"] = c_runoff * i_mm_hr * sdb["A_ha"] / 360.0
    k, d = nearest(sdb[["sdb_x", "sdb_y"]].to_numpy(), nodes[["xcoord", "ycoord"]].to_numpy())
    sdb["nearest_node"] = nodes["Nodes_id"].to_numpy()[k]
    sdb["dist_to_node"] = d
    load = (
        sdb.groupby("nearest_node", as_index=False)
        .agg(Q_node=("Q_sdb", "sum"), A_node=("A_sdb", "sum"), n_sdb=("sdb_id", "count"))
        .rename(columns={"nearest_node": "Nodes_id"})
    )
    nodes = nodes.merge(load, on="Nodes_id", how="left")
    nodes[["Q_node", "A_node"]] = nodes[["Q_node", "A_node"]].fillna(0.0)
    nodes["n_sdb"] = nodes["n_sdb"].fillna(0).astype(int)
    return nodes, sdb
