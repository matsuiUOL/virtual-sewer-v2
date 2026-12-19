#!/usr/bin/env bash
# Networks used in Matsui et al. (manuscript submitted to Environmental Modelling & Software).
#
# The input data of the Ichioka and Ebie-Konohana catchments (Osaka) are not
# distributed with this repository. Put them as
#   data/<area>/Nodes.csv  Branches.csv  sdb_catchment_voronoi.csv  pump.csv
#   data/<area>/outfalls.csv  (gravity outfalls: node_id,name)
#   data/<area>/mesh.dat  node.dat  (only for the L0 candidates)
# and run this script from the repository root.
set -e
run() {
  local of="--free-outfalls data/$1/outfalls.csv"
  [ "${NO_OUTFALLS:-0}" = 1 ] && of=""
  python -m vsn2 build --nodes data/$1/Nodes.csv --branches data/$1/Branches.csv \
      --inlets data/$1/sdb_catchment_voronoi.csv --stations "${STATIONS:-data/$1/pump.csv}" \
      $of --no-tables "${@:3}" --out out/$1/$2
}

for A in ichioka ebiekonohana; do
  # L3: locations and capacities of all stations (capacity-constrained allocation, kappa = 1.0)
  run $A L3 --kappa 1.0
  # sensitivity of the allocation (Supplementary Text S3)
  run $A kappa1.5 --kappa 1.5
  run $A kappa_inf --method nearest
  # L2: locations of all stations and the total capacity
  run $A L2 --method nearest --pump-capacity equal
  # branch-pipe settings (Supplementary Text S2)
  run $A L3_400mm --kappa 1.0 --branch-diameter 400
  run $A L3_spt_only --kappa 1.0 --spt-only
done

# L1: location of the largest station and the total capacity
run ichioka L1 --method single --single-station 1 --pump-capacity total
run ebiekonohana L1 --method single --single-station 6 --pump-capacity total

# L0: a single virtual outlet (lowest road node within 100 m of the shoreline)
mkdir -p out
python -m vsn2 outlets --nodes data/ichioka/Nodes.csv --mesh data/ichioka/mesh.dat \
    --vertices data/ichioka/node.dat --max-dist 50 100 200
printf 'pump_id,node_id,capacity,name\n1,449,71.31,L0_virtual_outlet\n' > out/ichioka_L0.csv
printf 'pump_id,node_id,capacity,name\n1,7238,153.23,L0_virtual_outlet\n' > out/ebiekonohana_L0.csv
NO_OUTFALLS=1 STATIONS=out/ichioka_L0.csv run ichioka L0 --method single --single-station 1 --pump-capacity free
NO_OUTFALLS=1 STATIONS=out/ebiekonohana_L0.csv run ebiekonohana L0 --method single --single-station 1 --pump-capacity free
# other capacities of the virtual outlet: --pump-capacity total (= actual total capacity)
# or a number (e.g. 1.2 x the total design flow: 98.66 for Ichioka, 285.94 for Ebie-Konohana)
