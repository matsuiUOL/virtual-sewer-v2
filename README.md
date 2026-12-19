# virtual-sewer-v2 (vsn2)

**vsn2** generates a synthetic storm-sewer network (manholes and conduits)
from open data: a road network, storm-inlet catchments, and the locations and
capacities of pumping stations or outlets. It writes the network as input files
(`manhole.dat`, `conduit.dat`, `pump.dat`) for a coupled 1D–2D urban flood model.
It is the second version of [Virtual-Sewer-Network](https://github.com/matsuiUOL/Virtual-Sewer-Network) (see
[Changes from v1](#changes-from-v1)).

![Overview](docs/overview.png)

*Top: the generation steps for a toy town with three pumping stations. Bottom: the
networks generated with four levels of pumping-station information. Line width is
proportional to pipe diameter; colours show the station each pipe drains to. The
figure is drawn by `docs/make_overview.py`.*

<!-- It was developed for

> Matsui, H., Koshiba, T., Wada, K., Liu, L., Kawaike, K. How much outlet information do
> synthetic sewer networks need for urban pluvial flood modelling? Comparing the
> effects of pipe detail and outlet information. *Manuscript submitted to
> Environmental Modelling & Software.* -->

The 1D–2D flood model itself is not part of this repository.

## Method

| Step | Module | What it does |
|---|---|---|
| 1 | `preprocess` | One storm inlet at the centroid of every road cell of the 2D mesh; every mesh cell drains to its nearest inlet (Voronoi partition). |
| 2 | `loads` | Design flow of each inlet by the rational method, *Q* = *C I A* / 360 (*C* = 0.7, *I* = 50 mm/h), gathered at the nearest road node. |
| 3 | `allocation` | Assignment of road nodes to stations (see below). |
| 4 | `design` | For each station, the shortest-path tree (SPT) on its road subgraph gives the trunk mains; flow is accumulated towards the station and the smallest diameter whose full-pipe capacity (Manning, *n* = 0.013, slope 1/1,000) covers it is chosen from 250–3,000 mm. Road segments outside the SPT get a fixed branch diameter (250 mm by default). |
| 5 | `invert` | Inverts are set 5 m below the ground at the stations and carried upstream along the SPT at a slope of 1/1,000, keeping at least 1.0 m of cover and at most 10 m of depth. |
| 6 | `export` | `manhole.dat`, `conduit.dat` and `pump.dat`. |

### Allocation of road nodes to stations

* **`capacity`** (default): a capacity-constrained transportation problem solved as a linear programme (HiGHS via SciPy),

  min Σ<sub>ij</sub> *Q<sub>i</sub> d<sub>ij</sub> x<sub>ij</sub>* subject to Σ<sub>j</sub> *x<sub>ij</sub>* = 1 and Σ<sub>i</sub> *Q<sub>i</sub> x<sub>ij</sub>* ≤ κ ρ *C<sub>j</sub>*, 0 ≤ *x<sub>ij</sub>* ≤ 1,

  where *d<sub>ij</sub>* is the shortest road distance from node *i* to station *j*, *Q<sub>i</sub>* the design flow of node *i*, *C<sub>j</sub>* the capacity of station *j*, and ρ = Σ*Q*/Σ*C*. Each node goes to the station with the largest *x<sub>ij</sub>*. Nodes without flow follow the majority of their neighbours, and nodes that cannot reach their station through their own region are moved to the adjacent region with the lowest load ratio. κ = 1 by default; κ → ∞ gives the nearest-station assignment.
* **`nearest`**: each node goes to the station nearest along the road network.
* **`single`**: all nodes go to one station (single outlet).

The four levels of outlet information in the paper correspond to

| Level | Known information | Command options |
|---|---|---|
| L3 | locations and capacities of all stations | `--kappa 1.0` |
| L2 | locations of all stations and the total capacity | `--method nearest --pump-capacity equal` |
| L1 | location of the largest station and the total capacity | `--method single --single-station <id> --pump-capacity total` |
| L0 | none (a single virtual outlet) | stations file with one virtual outlet, `--method single --single-station 1` |

## Changes from v1

v2 keeps the idea of [v1](https://github.com/matsuiUOL/Virtual-Sewer-Network), a sewer
network laid along the road network towards the pumping stations, and changes the
following.

* **Drainage areas of the pumping stations.** In v1, each station drained a circular
  area whose size depended on its capacity. In v2, every road node is allocated to a
  station by a capacity-constrained transportation problem on the road network, so
  the drainage areas follow the roads, cover the whole catchment, and receive a share
  of the design flow in proportion to the station capacity (tolerance κ).
* **Pipe diameters.** In v1, pipes inside the circles were given diameters of
  600–3,000 mm and all pipes outside them 600 mm. In v2, trunk mains are laid along the
  shortest paths to each station and sized from the accumulated design flow (rational
  method and Manning's formula); the other road segments, and the smallest diameter,
  are 250 mm by default.
* **Levels of outlet information.** Networks can also be generated when the station
  capacities are unknown (nearest station), when only the largest station is known
  (single outlet), or when no station is known (one virtual outlet; candidates from
  `vsn2 outlets`).
* **Evaluation.** v1 was evaluated against the actual pipes of 600 mm or larger; the
  networks of v2 were evaluated against the complete actual network.
* **Packaging.** Command-line interface, a toy example, tests, and a script that lists
  the commands used for the paper.

## Installation

Python 3.9 or later.

```bash
git clone https://github.com/matsuiUOL/virtual-sewer-v2.git
cd virtual-sewer-v2
pip install -e .            # numpy, pandas, networkx, scipy
pip install -e ".[gis]"     # optional: geopandas for tools/dat_to_gpkg.py
```

## Quick start (toy town, no real data needed)

```bash
bash examples/toy/run_levels.sh     # writes examples/toy/out/L3, L2, L1
pytest                              # runs the tests
```

## Usage

```bash
vsn2 build --nodes Nodes.csv --branches Branches.csv \
    --inlets sdb_catchment_voronoi.csv --stations pump.csv --out out/L3
```

| Option | Default | Meaning |
|---|---|---|
| `--method` | `capacity` | `capacity`, `nearest` or `single` |
| `--kappa` | `1.0` | capacity tolerance κ (`inf` allowed) |
| `--single-station` | – | `pump_id` of the outlet for `--method single` |
| `--branch-diameter` | `250` | diameter (mm) of segments outside the SPT; also the smallest trunk diameter |
| `--spt-only` | off | keep the trunk mains only |
| `--pump-capacity` | `actual` | capacities in `pump.dat`: `actual`, `equal`, `total`, `free` (unlimited) or a number |
| `--free-outfalls` | – | CSV (`node_id[,name]`) of gravity outfalls written as unlimited outflow |
| `--no-tables` | off | write the `.dat` files only |

Other commands:

```bash
# storm inlets and their catchment areas from the mesh of the 2D model
vsn2 inlets --mesh mesh.dat --inf inf.dat --cncheck cncheck.dat --out sdb_catchment_voronoi.csv
# candidate virtual outlets for L0 (lowest road nodes near the boundary of the main land area)
vsn2 outlets --nodes Nodes.csv --mesh mesh.dat --vertices node.dat --max-dist 50 100 200
# GeoPackage for QGIS (needs geopandas)
python tools/dat_to_gpkg.py --conduit conduit.dat --manhole manhole.dat --out network.gpkg --crs EPSG:2448
```

The functions can also be called from Python:

```python
import pandas as pd
from vsn2.pipeline import build, save, report

res = build(pd.read_csv("Nodes.csv"), pd.read_csv("Branches.csv"),
            pd.read_csv("sdb_catchment_voronoi.csv"), pd.read_csv("pump.csv"), kappa=1.0)
print(report(res))
save(res, "out/L3")
```

## Input files

All coordinates must be in one projected coordinate system (metres).

| File | Required columns | Notes |
|---|---|---|
| road nodes | `Nodes_id`, `xcoord`, `ycoord`, `z` | `z`: ground elevation (m) |
| road segments | `Branches_id`, `start_node_id`, `end_node_id`, `Length` | `Length` in m |
| storm inlets | `sdb_id`, `sdb_x`, `sdb_y`, `A_sdb` | `A_sdb`: catchment area (m²); made by `vsn2 inlets` |
| stations | `pump_id`, `node_id`, `capacity` | `node_id`: road node of the station; `capacity` in m³/s; optional `name` |

The mesh files (`mesh.dat`, `node.dat`, `inf.dat`, `cncheck.dat`) follow the
format of the 2D model; see the docstrings in `vsn2/preprocess.py`.

## Outputs

`manhole.dat`, `conduit.dat` and `pump.dat`, plus (unless `--no-tables`)
`nodes.csv`, `branches.csv` (design flow, diameter and invert of every segment),
`station_load_summary.csv` and `spt_summary.csv`. Manholes are the road nodes
used by at least one conduit, renumbered from 1 in order of `Nodes_id`.

## Notes on the behaviour

These follow from the method and were kept as used in the paper.

* A road segment on the border of two regions belongs to the region of its start
  node, so a node on the border can contribute its flow to two trunk networks. The
  flow reaching the stations therefore exceeds the total design flow by a few
  per cent (about 7 % in Ichioka and 3 % in Ebie–Konohana).
* Where several paths reach a node, the shallower invert is kept, and the cover
  limit can lower an upstream invert. A small share of trunk segments therefore
  has a slope below 1/1,000 or a reverse slope; they are flagged in
  `branches.csv` (`invert_design_flag`).
* Diameters are capped at 3,000 mm (`diameter_flag = exceed_max_diameter`).
* Ties in the order of the invert calculation are broken by pandas' default sort.
  Different pandas versions may therefore give inverts differing by a few
  centimetres at a few nodes.

## Reproducibility

`scripts/reproduce_paper.sh` lists the commands used for the networks of the
paper. The data of the study areas are not distributed. The package was checked
against the original research scripts: with Python 3.13, pandas 3.0,
networkx 3.7 and SciPy 1.18 and the same input files, it gives byte-identical
`manhole.dat` and `conduit.dat` for the capacity-constrained (κ = 1.0) and
nearest-station networks of both study areas and for the 400 mm and SPT-only
variants, and the same inlet catchments.

## Citation

See `CITATION.cff`. Please cite the paper above when using this software.

## License

MIT (see `LICENSE`).
