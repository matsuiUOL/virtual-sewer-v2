"""Command-line interface.

    python -m vsn2 build  --nodes Nodes.csv --branches Branches.csv \\
        --inlets sdb_catchment_voronoi.csv --stations pump.csv --out out/L3
    python -m vsn2 inlets --mesh mesh.dat --inf inf.dat --cncheck cncheck.dat \\
        --out sdb_catchment_voronoi.csv
    python -m vsn2 outlets --nodes Nodes.csv --mesh mesh.dat --vertices node.dat \\
        --max-dist 100
"""

import argparse
import sys

import pandas as pd

from . import __version__
from .pipeline import build, read_inputs, report, save
from .preprocess import (inlet_catchments, mesh_components, read_cncheck_dat, read_inf_dat, read_mesh_cells,
                         read_mesh_dat, read_node_dat, storm_inlets, virtual_outlet_candidates)


def _kappa(s):
    return float("inf") if s.lower() in ("inf", "infinity") else float(s)


def _capacity(s):
    return s if s in ("actual", "equal", "total", "free") else float(s)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="vsn2", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=__version__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("inlets", help="storm inlets and catchment areas from the mesh")
    p.add_argument("--mesh", required=True)
    p.add_argument("--inf", required=True)
    p.add_argument("--cncheck", required=True)
    p.add_argument("--out", default="sdb_catchment_voronoi.csv")

    o = sub.add_parser("outlets", help="candidate virtual outlets for level L0")
    o.add_argument("--nodes", required=True)
    o.add_argument("--mesh", required=True)
    o.add_argument("--vertices", required=True, help="node.dat of the mesh")
    o.add_argument("--max-dist", type=float, nargs="+", default=[50.0, 100.0, 200.0])
    o.add_argument("--top", type=int, default=5)

    b = sub.add_parser("build", help="generate a synthetic network")
    b.add_argument("--nodes", required=True, help="road nodes: Nodes_id, xcoord, ycoord, z")
    b.add_argument("--branches", required=True,
                   help="road segments: Branches_id, start_node_id, end_node_id, Length")
    b.add_argument("--inlets", required=True, help="storm inlets: sdb_id, sdb_x, sdb_y, A_sdb")
    b.add_argument("--stations", required=True, help="stations: pump_id, node_id, capacity[, name]")
    b.add_argument("--method", choices=["capacity", "nearest", "single"], default="capacity")
    b.add_argument("--kappa", type=_kappa, default=1.0,
                   help="capacity tolerance of the capacity-constrained allocation (default 1.0)")
    b.add_argument("--single-station", type=int, help="pump_id of the outlet for --method single")
    b.add_argument("--branch-diameter", type=int, default=250,
                   help="diameter (mm) of segments outside the trunk mains (default 250)")
    b.add_argument("--spt-only", action="store_true", help="keep the trunk mains only")
    b.add_argument("--pump-capacity", type=_capacity, default="actual",
                   help="capacities in pump.dat: actual, equal, total, free or a number")
    b.add_argument("--free-outfalls", help="CSV of gravity outfalls (node_id[, name])")
    b.add_argument("--out", required=True)
    b.add_argument("--no-tables", action="store_true", help="write the .dat files only")

    a = ap.parse_args(argv)
    if a.cmd == "inlets":
        mesh = read_mesh_dat(a.mesh)
        sdb = storm_inlets(mesh, read_inf_dat(a.inf), read_cncheck_dat(a.cncheck))
        out, _ = inlet_catchments(mesh, sdb)
        out.to_csv(a.out, index=False)
        print(f"{len(out)} inlets, total area {out['A_sdb'].sum() / 1e4:.1f} ha -> {a.out}")
        return 0

    if a.cmd == "outlets":
        nodes = pd.read_csv(a.nodes)
        xy = read_node_dat(a.vertices)
        cells, area = read_mesh_cells(a.mesh)
        comp, boundary = mesh_components(len(xy), cells, area)
        for d in a.max_dist:
            c = virtual_outlet_candidates(nodes, xy, comp, boundary, d)
            print(f"within {d:g} m: {len(c)} nodes; lowest:")
            print(c.head(a.top)[["Nodes_id", "z", "xcoord", "ycoord", "dist_bnd"]].round(2).to_string(index=False))
        return 0

    nodes, branches, sdb, stations = read_inputs(a.nodes, a.branches, a.inlets, a.stations)
    res = build(nodes, branches, sdb, stations, method=a.method, kappa=a.kappa,
                single_station=a.single_station, branch_diameter_mm=a.branch_diameter,
                spt_only=a.spt_only)
    pump_st = stations
    if a.method == "single":
        pump_st = stations[stations["pump_id"] == a.single_station]
    fo = pd.read_csv(a.free_outfalls) if a.free_outfalls else None
    save(res, a.out, pump_capacity=a.pump_capacity, free_outfalls=fo,
         total_capacity=stations["capacity"].sum(), pump_stations=pump_st, tables=not a.no_tables)
    print(report(res))
    print(f"-> {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
