"""Run the whole generation from input tables to model files."""

from pathlib import Path

import numpy as np
import pandas as pd

from .allocation import allocate, over_share
from .design import design_network
from .export import build_model_tables, write_conduit_dat, write_manhole_dat, write_pump_dat
from .invert import set_inverts
from .loads import node_loads


def build(nodes, branches, sdb, stations, method="capacity", kappa=1.0, single_station=None,
          branch_diameter_mm=250, spt_only=False):
    """Generate a synthetic network.

    Parameters
    ----------
    nodes : road nodes (Nodes_id, xcoord, ycoord, z)
    branches : road segments (Branches_id, start_node_id, end_node_id, Length)
    sdb : storm inlets with catchment area (sdb_id, sdb_x, sdb_y, A_sdb in m2)
    stations : pumping stations or outlets (pump_id, node_id, capacity in m3/s)
    method, kappa, single_station : see :func:`vsn2.allocation.allocate`
    branch_diameter_mm : diameter of segments outside the SPT (e.g. 250 or 400)
    spt_only : drop the segments outside the SPT

    Returns a dict of DataFrames: nodes, branches, sdb, stations, spt_summary,
    manholes and conduits.
    """
    nodes, sdb = node_loads(nodes, sdb)
    nodes, branches, st = allocate(nodes, branches, stations, method=method, kappa=kappa,
                                   single_station=single_station)
    nodes, branches, summary = design_network(nodes, branches, stations, branch_diameter_mm)
    if spt_only:
        branches = branches[branches["is_spt_edge"] == 1].copy()
    nodes, branches = set_inverts(nodes, branches, stations)
    mh, conduits = build_model_tables(nodes, branches, spt_only=spt_only)
    return {"nodes": nodes, "branches": branches, "sdb": sdb, "stations": st,
            "spt_summary": summary, "manholes": mh, "conduits": conduits}


def save(result, out_dir, pump_capacity="actual", free_outfalls=None, total_capacity=None,
         pump_stations=None, tables=True):
    """Write manhole.dat, conduit.dat, pump.dat and (optionally) the CSV tables."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    write_manhole_dat(result["manholes"], out / "manhole.dat")
    write_conduit_dat(result["conduits"], out / "conduit.dat")
    st = result["stations"] if pump_stations is None else pump_stations
    write_pump_dat(st, result["manholes"], out / "pump.dat", capacity=pump_capacity,
                   free_outfalls=free_outfalls, total_capacity=total_capacity)
    if tables:
        result["nodes"].to_csv(out / "nodes.csv", index=False)
        result["branches"].to_csv(out / "branches.csv", index=False)
        result["stations"].to_csv(out / "station_load_summary.csv", index=False)
        result["spt_summary"].to_csv(out / "spt_summary.csv", index=False)


def report(result):
    """Short text summary of a generated network."""
    c, st, nd = result["conduits"], result["stations"], result["nodes"]
    L = np.hypot(c["x2"] - c["x1"], c["y2"] - c["y1"])
    trunk = result["branches"]["is_spt_edge"].to_numpy() == 1
    lines = [f"manholes {len(result['manholes'])}, conduits {len(c)} (trunk {trunk.sum()})",
             f"total design flow {nd['Q_node'].sum():.2f} m3/s, total capacity {st['capacity'].sum():.2f} m3/s",
             f"pipe volume {np.sum(np.pi * (c['D_mm'] / 1000) ** 2 / 4 * L):,.0f} m3, "
             f"largest diameter {c['D_mm'].max()} mm",
             f"over_share {over_share(nd, st):.2f}"]
    return "\n".join(lines)


def read_inputs(nodes, branches, sdb, stations):
    """Read the four input CSV files."""
    return tuple(pd.read_csv(p) for p in (nodes, branches, sdb, stations))
