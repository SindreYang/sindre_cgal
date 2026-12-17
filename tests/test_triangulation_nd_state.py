"""覆盖真正的低秩、∞单元、定位、一般插入与动态维正则冲突。"""

import numpy as np
import pytest

from sindre_cgal.triangulation_nd import (
    DelaunayTriangulationND,
    RegularTriangulationND,
    TriangulationND,
)

P = np.vstack((np.zeros(4), np.eye(4)))
MID = np.full(4, 0.125)


def test_plain_low_rank_and_infinite_cells_have_real_neighbors():
    tr = TriangulationND(P[:3])
    assert tr.get_dimension() == 2 and tr.is_valid()
    finite = tr.get_cells()
    all_cells = tr.get_cells(include_infinite=True)
    assert finite.simplices.shape == (1, 3)
    assert all_cells.simplices.shape == (4, 3)
    assert np.count_nonzero(all_cells.infinite) == 3
    assert np.all(all_cells.neighbors >= 0)
    assert np.any(all_cells.simplices == -1)
    assert tr.get_location([0.1, 0.1, 0, 0]).kind == "full_cell"
    assert tr.get_location([0.1, 0.1, 0.1, 0]).kind == "outside_affine_hull"
    assert tr.insert_outside(P[3]) == 3


def test_plain_native_locate_and_local_insert_preserve_sites():
    tr = TriangulationND(P)
    location = tr.get_location(MID)
    assert location.kind == "full_cell" and set(location.simplex) == set(range(5))
    assert set(tr.get_containing_cell(MID)) == set(range(5))
    with pytest.raises(ValueError, match="selected"):
        tr.insert_in_simplex(MID, [0, 1])
    assert tr.insert_in_simplex(MID, [0, 1, 2, 3, 4]) == 5
    assert len(tr.get_cells().simplices) == 5
    assert tr.insert_outside([2, 0, 0, 0]) == 6
    assert tr.insert([0.2, 0.2, 0.2, 0.2]) == 7
    assert tr.is_valid()


def test_plain_cavity_validates_and_uses_native_hole_insert():
    tr = TriangulationND(P)
    with pytest.raises(ValueError, match="cell row"):
        tr.insert_in_cavity(MID, [1])
    assert tr.insert_in_cavity(MID, [0]) == 5
    assert len(tr.get_cells().simplices) == 5 and tr.is_valid()
    with pytest.raises(ValueError, match="lose existing"):
        tr.insert_in_cavity([0.125, 0.125, 0.125, 0.25], np.arange(5))


def test_delaunay_native_conflicts_and_remove():
    tr = DelaunayTriangulationND(P)
    cells, boundary = tr.get_conflicts(MID)
    assert cells.shape == (1, 5) and boundary.shape == (5, 4)
    assert len(tr.get_cells().simplices) == 1
    index = tr.insert(MID)
    assert index == 5
    tr.remove(index)
    assert tr.is_valid() and len(tr.get_cells().simplices) == 1
    assert tr.insert(MID) == 6


def test_regular_conditionally_inserts_in_star_and_preserves_hidden_candidates():
    tr = RegularTriangulationND(P, np.zeros(len(P)))
    cells, boundary = tr.get_conflicts(MID)
    assert cells.shape == (1, 5) and boundary.shape == (5, 4)
    assert tr.insert_if_in_star(MID, 0, weight=-100) is None
    assert tr.get_hidden_vertices().tolist() == []
    assert tr.insert_if_in_star(MID, 0) == 5
    hidden = [0.06, 0.06, 0.06, 0.06]
    cells, boundary = tr.get_conflicts(hidden, weight=-100)
    assert not len(cells) and not len(boundary)
    assert tr.insert(hidden, weight=-100) == 6
    assert tr.get_hidden_vertices().tolist() == [6]
    assert tr.is_valid()
