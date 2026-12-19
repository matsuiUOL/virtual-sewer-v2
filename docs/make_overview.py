"""Draw docs/overview.png (README figure) from the toy town.

Run from the repository root:  python docs/make_overview.py
"""
import subprocess
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from vsn2.pipeline import build  # noqa: E402

subprocess.run([sys.executable, str(ROOT / "examples/toy/make_toy_data.py")], check=True)
D = ROOT / "examples/toy/data"
n, b, s, st = (pd.read_csv(D / f) for f in ["Nodes.csv", "Branches.csv", "inlets.csv", "stations.csv"])
res = {"L3": build(n, b, s, st, kappa=1.0), "L2": build(n, b, s, st, method="nearest"),
       "L1": build(n, b, s, st, method="single", single_station=1)}
w = n[n.xcoord < 10].sort_values("z").iloc[0]  # lowest node on the west edge
v = pd.DataFrame({"pump_id": [1], "node_id": [int(w.Nodes_id)], "capacity": [st.capacity.sum()], "name": ["virtual"]})
res["L0"] = build(n, b, s, v, method="single", single_station=1)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
COL = {1: "#0072B2", 2: "#D55E00", 3: "#009E73"}
nn = n.set_index("Nodes_id")
near = res["L2"]["nodes"].set_index("Nodes_id").pump_id


def draw_st(ax, stations):
    for _, r in stations.iterrows():
        x, y = nn.loc[r.node_id, ["xcoord", "ycoord"]]
        ax.plot(x, y, "s", ms=4 + 2.2 * r.capacity, mfc="white", mec="k", mew=1.0, zorder=5)


def draw_net(ax, r, stations, zones=True):
    br = r["branches"]
    p1 = nn.loc[br.start_node_id, ["xcoord", "ycoord"]].to_numpy()
    p2 = nn.loc[br.end_node_id, ["xcoord", "ycoord"]].to_numpy()
    d = np.where(br.is_spt_edge == 1, br.D_design_mm, 250).astype(float)
    cols = np.array([COL.get(int(z), "#888888") if (zones and z == z) else "#888888" for z in br.pump_id])
    o = np.argsort(d)
    ax.add_collection(LineCollection(np.stack([p1, p2], 1)[o], colors=cols[o], linewidths=(0.35 + d / 650)[o], capstyle="round"))
    draw_st(ax, stations)


def frame(ax):
    ax.set_aspect("equal"); ax.set_xlim(-45, 945); ax.set_ylim(-45, 705); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_linewidth(0.5); sp.set_color("0.6")


fig = plt.figure(figsize=(8.0, 5.55))
gs = fig.add_gridspec(2, 12, height_ratios=[1.3, 1], hspace=0.62, wspace=0.6, left=0.01, right=0.99, top=0.865, bottom=0.075)
a, b_, c = (fig.add_subplot(gs[0, 4 * i:4 * i + 4]) for i in range(3))
row = [fig.add_subplot(gs[1, 3 * i:3 * i + 3]) for i in range(4)]
r3 = res["L3"]; nd = r3["nodes"].set_index("Nodes_id"); br = r3["branches"]
seg = np.stack([nn.loc[br.start_node_id, ["xcoord", "ycoord"]].to_numpy(), nn.loc[br.end_node_id, ["xcoord", "ycoord"]].to_numpy()], 1)

a.add_collection(LineCollection(seg, colors="#BBBBBB", linewidths=0.6))
a.scatter(nd.xcoord, nd.ycoord, s=7, c="#555555", lw=0, zorder=3)
draw_st(a, st); frame(a)
for _, r in st.iterrows():
    x, y = nn.loc[r.node_id, ["xcoord", "ycoord"]]
    dx, dy = (40, 30) if r.pump_id == 3 else (45, -8)
    a.text(x + dx, y + dy, f"{r.capacity:g} m³/s", fontsize=7.5, va="center", zorder=6, bbox=dict(fc="white", ec="none", pad=0.4))
a.set_title("1  Road network, design flow\n    at nodes, pumping stations", loc="left", fontsize=9)

b_.add_collection(LineCollection(seg, colors="#DDDDDD", linewidths=0.6))
b_.scatter(nd.xcoord, nd.ycoord, s=16, c=[COL[int(z)] for z in nd.pump_id], lw=0, zorder=3)
moved = nd.pump_id != near.loc[nd.index]
b_.scatter(nd.xcoord[moved], nd.ycoord[moved], s=48, facecolors="none", edgecolors="k", lw=0.7, zorder=4)
draw_st(b_, st); frame(b_)
b_.set_title("2  Allocate nodes to stations\n    (load ≤ κ × capacity share)", loc="left", fontsize=9)

draw_net(c, r3, st); frame(c)
c.set_title("3  Trunk mains along shortest\n    paths, sized by Manning", loc="left", fontsize=9)

levels = [("L3", "All stations, location\n      + capacity", st), ("L2", "All stations,\n      location only", st),
          ("L1", "Largest station\n      only", st[st.pump_id == 1]), ("L0", "No station data:\n      virtual outlet", v)]
for ax, (k, t, s_) in zip(row, levels):
    r = res[k]; draw_net(ax, r, s_, zones=k in ("L3", "L2")); frame(ax)
    cd = r["conduits"]; vol = (np.pi * (cd.D_mm / 1000) ** 2 / 4 * np.hypot(cd.x2 - cd.x1, cd.y2 - cd.y1)).sum()
    ax.set_title(f"{k}  {t}", loc="left", fontsize=8.5)
    ax.text(0.0, -0.035, f"pipe volume {vol / 1e3:.1f}×10³ m³", transform=ax.transAxes, fontsize=7.5, va="top")

fig.text(0.01, a.get_position().y1 + 0.105, "Generation steps (level L3, κ = 1.0)", fontsize=9, fontweight="bold")
fig.text(0.01, row[0].get_position().y1 + 0.095, "Levels of pumping-station information (same roads and design flow)", fontsize=9, fontweight="bold")
h = [Line2D([], [], color="0.3", lw=0.35 + d / 650, label=f"{d:,} mm") for d in (250, 1000, 2000)]
h += [Line2D([], [], ls="", marker="s", mfc="white", mec="k", ms=7, label="pumping station / outlet"),
      Line2D([], [], ls="", marker="o", mfc="none", mec="k", ms=6, label="node moved by the capacity limit")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, -0.005), ncol=5, fontsize=7.5, frameon=False, handlelength=1.6, columnspacing=1.2)
fig.savefig(Path(__file__).with_name("overview.png"), dpi=200)
