"""Convert conduit.dat and manhole.dat to a GeoPackage for QGIS.

Requires geopandas and shapely (not needed by vsn2 itself).

    python tools/dat_to_gpkg.py --conduit conduit.dat --manhole manhole.dat \\
        --out sewer_network.gpkg --crs EPSG:2448

The GeoPackage has two layers: ``conduits`` (LineString) and ``manholes`` (Point).
"""

import argparse
from pathlib import Path

import geopandas as gpd
from shapely.geometry import LineString, Point


def _rows(path):
    lines = [ln.split() for ln in Path(path).read_text(errors="ignore").splitlines() if ln.strip()]
    return lines[2:]


def read_conduit_dat(path):
    recs = []
    for t in _rows(path):
        ipt = int(t[12])
        xy = [(float(t[13 + 2 * k]), float(t[14 + 2 * k])) for k in range(ipt)]
        recs.append({"id": int(t[0]), "diam_mm": max(float(t[4]), float(t[5])), "rn": float(t[6]),
                     "slp": float(t[7]), "bsup": float(t[8]), "bsdw": float(t[9]),
                     "mhup": int(t[10]), "mhdw": int(t[11]), "geometry": LineString(xy)})
    return gpd.GeoDataFrame(recs, geometry="geometry")


def read_manhole_dat(path):
    recs = []
    for t in _rows(path):
        num = int(t[7])
        recs.append({"id": int(t[0]), "bs_mh": float(t[5]), "area": float(t[6]), "num": num,
                     "isw_mh": " ".join(t[8:8 + num]), "geometry": Point(float(t[3]), float(t[4]))})
    return gpd.GeoDataFrame(recs, geometry="geometry")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--conduit", default="conduit.dat")
    ap.add_argument("--manhole", default="manhole.dat")
    ap.add_argument("--out", default="sewer_network.gpkg")
    ap.add_argument("--crs", default="EPSG:2448", help="CRS of the coordinates (default: JGD2000 zone VI)")
    a = ap.parse_args()
    out = Path(a.out)
    if out.exists():
        out.unlink()
    c = read_conduit_dat(a.conduit).set_crs(a.crs)
    m = read_manhole_dat(a.manhole).set_crs(a.crs)
    c.to_file(out, layer="conduits", driver="GPKG")
    m.to_file(out, layer="manholes", driver="GPKG")
    print(f"{out}: {len(c)} conduits, {len(m)} manholes")


if __name__ == "__main__":
    main()
