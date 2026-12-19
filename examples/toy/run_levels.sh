#!/usr/bin/env bash
# Build the four levels of outlet information for the toy town.
set -e
cd "$(dirname "$0")"
export PYTHONPATH="$(cd ../.. && pwd)${PYTHONPATH:+:$PYTHONPATH}"
python make_toy_data.py
D="--nodes data/Nodes.csv --branches data/Branches.csv --inlets data/inlets.csv --stations data/stations.csv"

# L3: locations and capacities of all stations (capacity-constrained allocation)
python -m vsn2 build $D --kappa 1.0 --free-outfalls data/outfalls.csv --out out/L3
# L2: locations of all stations and the total capacity (nearest station, equal split)
python -m vsn2 build $D --method nearest --pump-capacity equal --free-outfalls data/outfalls.csv --out out/L2
# L1: location of the largest station and the total capacity
python -m vsn2 build $D --method single --single-station 1 --pump-capacity total --free-outfalls data/outfalls.csv --out out/L1
