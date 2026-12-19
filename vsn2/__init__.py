"""vsn2 (virtual-sewer-v2): synthetic storm-sewer networks from open data.

The package generates a synthetic storm-sewer network (manholes and conduits)
from a road network, storm-inlet catchments and the locations and capacities of
pumping stations or outlets. The steps are

1. preprocess  -- storm inlets and their catchment areas from a computational mesh
2. loads       -- design flow of each inlet (rational method) gathered at road nodes
3. allocation  -- assignment of road nodes to stations (capacity-constrained LP,
                  nearest station, or a single outlet)
4. design      -- shortest-path-tree trunk mains and pipe diameters (Manning)
5. invert      -- invert elevations from the stations upstream
6. export      -- manhole.dat / conduit.dat / pump.dat for the 1D-2D model
"""

__version__ = "2.0.0"
