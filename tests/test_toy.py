"""Checks on the toy town (run ``pytest`` from the repository root)."""

import subprocess
import sys
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
import pytest

from vsn2.allocation import allocate, distance_matrix, over_share, road_graph
from vsn2.design import DIAMETERS_MM, manning_full_circular
from vsn2.loads import node_loads
from vsn2.pipeline import build, save

TOY = Path(__file__).resolve().parents[1] / "examples" / "toy"


@pytest.fixture(scope="module")
def data():
    if not (TOY / "data" / "Nodes.csv").exists():
        subprocess.run([sys.executable, str(TOY / "make_toy_data.py")], check=True)
    return {k: pd.read_csv(TOY / "data" / f) for k, f in
            [("nodes", "Nodes.csv"), ("branches", "Branches.csv"),
             ("sdb", "inlets.csv"), ("stations", "stations.csv")]}


@pytest.fixture(scope="module")
def l3(data):
    return build(data["nodes"], data["branches"], data["sdb"], data["stations"], kappa=1.0)


def test_loads_conserve_flow(data):
    nodes, sdb = node_loads(data["nodes"], data["sdb"])
    assert np.isclose(nodes["Q_node"].sum(), sdb["Q_sdb"].sum())
    assert np.isclose(sdb["Q_sdb"].iloc[0], 0.7 * 50.0 * 0.04 / 360.0)


def test_capacity_allocation_reduces_overload(data):
    nodes, _ = node_loads(data["nodes"], data["sdb"])
    n1, _, s1 = allocate(nodes, data["branches"], data["stations"], kappa=1.0)
    ninf, _, sinf = allocate(nodes, data["branches"], data["stations"], method="nearest")
    assert over_share(n1, s1) < over_share(ninf, sinf)
    assert over_share(n1, s1) < 0.05


def test_nearest_is_shortest_road_distance(data):
    nodes, _ = node_loads(data["nodes"], data["sdb"])
    n, _, _ = allocate(nodes, data["branches"], data["stations"], method="nearest")
    G = road_graph(nodes, data["branches"])
    D = distance_matrix(G, nodes["Nodes_id"].to_numpy(), data["stations"]["node_id"].to_numpy())
    expected = data["stations"]["pump_id"].to_numpy()[np.argmin(D, axis=1)]
    assert (n["pump_id"].to_numpy() == expected).all()


def test_regions_are_contiguous(l3, data):
    G = road_graph(l3["nodes"], data["branches"])
    for st in data["stations"].itertuples():
        members = l3["nodes"].loc[l3["nodes"]["pump_id"] == st.pump_id, "Nodes_id"].tolist()
        assert nx.is_connected(G.subgraph(members + [st.node_id]))


def test_trunk_flow_reaches_station(l3):
    # nodes on region boundaries can be counted in two regions (see README),
    # so the flow reaching the stations is at least the total design flow
    total = l3["spt_summary"]["Q_total"].sum()
    assert total >= l3["nodes"]["Q_node"].sum() - 1e-9


def test_diameters_cover_design_flow(l3):
    t = l3["branches"][l3["branches"]["is_spt_edge"] == 1]
    ok = t["diameter_flag"] != "exceed_max_diameter"
    assert (t.loc[ok, "Q_full"] >= t.loc[ok, "Q_design"]).all()
    q, _ = manning_full_circular(t["D_design_mm"].to_numpy() / 1000.0, 1 / 1000)
    assert np.allclose(q, t["Q_full"])
    assert set(t["D_design_mm"]) <= set(DIAMETERS_MM)


def test_inverts_are_set_on_the_trunk(l3):
    t = l3["branches"][l3["branches"]["is_spt_edge"] == 1]
    assert (t["invert_design_flag"] != "missing_node_invert").all()
    st = l3["nodes"][l3["nodes"]["invert_flag"] == "pump"]
    assert np.allclose(st["manhole_depth"], 5.0)


def test_spt_only_and_branch_diameter(data):
    r = build(data["nodes"], data["branches"], data["sdb"], data["stations"], spt_only=True)
    assert len(r["conduits"]) == (r["branches"]["is_spt_edge"] == 1).sum()
    r4 = build(data["nodes"], data["branches"], data["sdb"], data["stations"], branch_diameter_mm=400)
    assert r4["conduits"]["D_mm"].min() == 400


def test_dat_files(l3, data, tmp_path):
    save(l3, tmp_path, pump_capacity="equal")
    c = (tmp_path / "conduit.dat").read_text().splitlines()
    m = (tmp_path / "manhole.dat").read_text().splitlines()
    p = (tmp_path / "pump.dat").read_text().splitlines()
    assert int(c[0]) == len(c) - 2 == len(data["branches"])
    assert int(m[0]) == len(m) - 2
    caps = [float(s.split()[1]) for s in p[1:]]
    assert np.allclose(caps, data["stations"]["capacity"].mean(), atol=0.005)
