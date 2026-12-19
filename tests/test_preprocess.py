"""Reading the mesh files and building inlet catchments on a two-cell mesh."""

import numpy as np

from vsn2.preprocess import (inlet_catchments, mesh_components, read_cncheck_dat, read_inf_dat,
                                  read_mesh_cells, read_mesh_dat, read_node_dat, storm_inlets)

MESH = """ 2
       1    3            1       2       3
                    1       2       3
             50.0 1.0 1.0
                   0.3      0.3      0.3
       2    3            2       4       3
                    4       5       2
             50.0 2.0 2.0
                   0.3      0.3      0.3
"""
NODE = "4\n1 0 0\n2 3 0\n3 0 3\n4 3 3\n"


def test_mesh_inlets_and_components(tmp_path):
    (tmp_path / "mesh.dat").write_text(MESH)
    (tmp_path / "node.dat").write_text(NODE)
    (tmp_path / "inf.dat").write_text("\n\n    1    1\n    2    0\n")
    (tmp_path / "cncheck.dat").write_text("1 10 3\n2 11 4\n")

    mesh = read_mesh_dat(tmp_path / "mesh.dat")
    assert mesh[["me", "area", "x", "y"]].to_numpy().tolist() == [[1, 50, 1, 1], [2, 50, 2, 2]]
    sdb = storm_inlets(mesh, read_inf_dat(tmp_path / "inf.dat"), read_cncheck_dat(tmp_path / "cncheck.dat"))
    assert sdb["me"].tolist() == [1]
    out, cells = inlet_catchments(mesh, sdb)
    assert out["A_sdb"].tolist() == [100.0] and out["n_mesh"].tolist() == [2]

    xy = read_node_dat(tmp_path / "node.dat")
    c, area = read_mesh_cells(tmp_path / "mesh.dat")
    comp, boundary = mesh_components(len(xy), c, area)
    assert (comp == 0).all()
    assert np.array_equal(boundary, [0, 1, 2, 3])
