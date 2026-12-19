"""Create a small synthetic town for trying vsn2 (no real data needed).

The town is a 16 x 12 road grid (60 m blocks) on ground sloping gently towards
the west, with three pumping stations of different capacities. Every 20 m x 20 m
cell drains to a storm inlet at its centre.
"""

from pathlib import Path

import numpy as np
import pandas as pd

out = Path(__file__).with_name("data")
out.mkdir(exist_ok=True)
rng = np.random.default_rng(0)

nx_, ny_, dx = 16, 12, 60.0
ii, jj = np.meshgrid(np.arange(nx_), np.arange(ny_), indexing="ij")
x = ii.ravel() * dx + rng.uniform(-4, 4, ii.size)
y = jj.ravel() * dx + rng.uniform(-4, 4, ii.size)
z = 0.5 + 0.0015 * x + rng.uniform(-0.2, 0.2, ii.size)
nodes = pd.DataFrame({"Nodes_id": np.arange(1, ii.size + 1), "xcoord": x.round(2),
                      "ycoord": y.round(2), "z": z.round(2)})

nid = lambda i, j: i * ny_ + j + 1
edges = [(nid(i, j), nid(i + 1, j)) for i in range(nx_ - 1) for j in range(ny_)]
edges += [(nid(i, j), nid(i, j + 1)) for i in range(nx_) for j in range(ny_ - 1)]
xy = nodes.set_index("Nodes_id")[["xcoord", "ycoord"]]
branches = pd.DataFrame(edges, columns=["start_node_id", "end_node_id"])
branches["Length"] = np.hypot(*(xy.loc[branches.start_node_id].to_numpy()
                                - xy.loc[branches.end_node_id].to_numpy()).T)
branches.insert(1, "Branches_id", np.arange(1, len(branches) + 1))
branches = branches[["Length", "Branches_id", "start_node_id", "end_node_id"]]

g = np.arange(10.0, (nx_ - 1) * dx, 20.0)
h = np.arange(10.0, (ny_ - 1) * dx, 20.0)
gx, gy = np.meshgrid(g, h, indexing="ij")
sdb = pd.DataFrame({"sdb_id": np.arange(1, gx.size + 1), "sdb_x": gx.ravel(),
                    "sdb_y": gy.ravel(), "A_sdb": 400.0})

stations = pd.DataFrame({"pump_id": [1, 2, 3],
                         "node_id": [nid(0, 2), nid(0, 9), nid(7, 0)],
                         "capacity": [2.4, 1.4, 1.0],
                         "name": ["West-1", "West-2", "South"]})
outfalls = pd.DataFrame({"node_id": [nid(15, 11)], "name": ["Outfall-NE"]})

nodes.to_csv(out / "Nodes.csv", index=False)
branches.to_csv(out / "Branches.csv", index=False)
sdb.to_csv(out / "inlets.csv", index=False)
stations.to_csv(out / "stations.csv", index=False)
outfalls.to_csv(out / "outfalls.csv", index=False)
print(f"{len(nodes)} nodes, {len(branches)} segments, {len(sdb)} inlets, "
      f"total area {sdb.A_sdb.sum() / 1e4:.1f} ha -> {out}")
