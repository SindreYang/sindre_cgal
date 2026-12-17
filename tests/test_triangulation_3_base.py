"""逐项回归基础三维定位、插入、翻转、层次定位和线段行走。"""

import numpy as np
import pytest

from sindre_cgal.triangulation_3 import BaseTriangulation3, FastTriangulation3

TET = np.vstack((np.zeros(3), np.eye(3)))


def test_native_location_and_invalidated_location():
    tr = BaseTriangulation3(TET)
    at_vertex = tr.get_location([0, 0, 0])
    assert at_vertex.kind == "vertex" and at_vertex.vertex_ids.tolist() == [0]
    assert tr.insert_located(at_vertex) == 0
    location = tr.get_location([0.1, 0.1, 0.1])
    assert location.kind == "cell" and set(location.vertex_ids.tolist()) == {0, 1, 2, 3}
    with pytest.raises(ValueError, match="earlier"):
        BaseTriangulation3(TET).insert_located(location)
    assert tr.insert_located(location) == 4
    assert tr.get_finite_cells().shape == (4, 4)
    with pytest.raises(ValueError, match="earlier"):
        tr.insert_located(location)
    assert tr.insert([0.09, 0.09, 0.09]) == 5
    assert tr.insert([0.09, 0.09, 0.09]) == 5


def test_native_insert_outside_convex_and_affine_hull():
    tr = BaseTriangulation3(TET[:3])
    assert tr.get_dimension() == 2
    assert tr.get_location([0.2, 0.2, 0.1]).kind == "outside_affine_hull"
    assert tr.insert_outside([0.2, 0.2, 0.1]) == 3
    assert tr.get_dimension() == 3
    assert tr.get_location([5, 0, 0]).kind == "outside_convex_hull"
    assert tr.insert_outside([5, 0, 0]) == 4
    with pytest.raises(ValueError, match="outside"):
        tr.insert_outside([0, 0, 0])
    with pytest.raises(ValueError, match="Duplicate"):
        BaseTriangulation3([[0, 0, 0], [0, 0, 0]])


def test_native_flip_bipyramid_both_directions():
    tr = BaseTriangulation3([[-1, -1, 0], [1, -1, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]])
    assert len(tr.get_finite_cells()) == 2
    assert tr.flip_facet([0, 1, 2])
    assert len(tr.get_finite_cells()) == 3
    assert tr.flip_edge(3, 4)
    assert len(tr.get_finite_cells()) == 2
    assert not tr.flip_facet([0, 1, 3])
    with pytest.raises(ValueError, match="not an edge"):
        tr.flip_edge(3, 4)


def test_native_segment_cells_and_mixed_simplices():
    tr = BaseTriangulation3(TET)
    simplices = tr.get_segment_simplices(TET[0], TET[1])
    assert simplices[:, 0].tolist() == [0, 1, 0]
    assert set(simplices[1, 1:3].tolist()) == {0, 1}
    cells = tr.get_segment_cells([0.1, 0.1, 0.1], [0.2, 0.2, 0.2])
    assert cells.shape == (1, 4) and set(cells[0].tolist()) == {0, 1, 2, 3}
    with pytest.raises(ValueError, match="different"):
        tr.get_segment_cells(TET[0], TET[0])


def test_native_hierarchy_location():
    tr = FastTriangulation3(TET)
    kind, indices = tr.get_location([0.1, 0.1, 0.1])
    assert kind == "cell" and set(indices.tolist()) == {0, 1, 2, 3}
    kind, indices = tr.get_location([10, 10, 10])
    assert kind == "outside_convex_hull" and len(indices) == 0
