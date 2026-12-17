"""覆盖正则三维剖分的隐点恢复、幂谓词、原生冲突区域和对偶。"""

import numpy as np
import pytest

from sindre_cgal.triangulation_3 import RegularTriangulation3

TET = np.vstack((np.zeros(3), np.eye(3)))


def test_insertion_hides_sites_and_visible_removal_restores_original_ids():
    tr = RegularTriangulation3(TET, [0, 0, 0, 0])
    heavier = tr.insert([0, 0, 0], 5)
    assert heavier == 4 and tr.get_hidden_vertices().tolist() == [0]
    assert tr.get_nearest_power_vertex([0, 0, 0]) == heavier
    assert heavier in tr.get_finite_cells() and 0 not in tr.get_finite_cells()
    with pytest.raises(ValueError, match="non-visible"):
        tr.remove(0)
    tr.remove(heavier)
    assert tr.get_hidden_vertices().tolist() == []
    assert tr.get_nearest_power_vertex([0, 0, 0]) == 0
    assert tr.insert([0, 0, 0], 5) == 5
    with pytest.raises(ValueError, match="Duplicate"):
        RegularTriangulation3(np.vstack((TET, TET[0])), np.zeros(5))


def test_power_nearest_really_uses_weights():
    tr = RegularTriangulation3([[0, 0, 0], [2, 0, 0]], [0, 6])
    assert tr.get_nearest_power_vertex([0, 0, 0]) == 1
    assert RegularTriangulation3(np.empty((0, 3)), []).get_nearest_power_vertex([0, 0, 0]) is None


def test_native_power_1d_requires_existing_adjacent_finite_edge():
    tr = RegularTriangulation3([[0, 0, 0], [2, 0, 0]], [0, 0])
    assert tr.get_power_segment_side(0, 1, [1, 0, 0]) == 1
    assert tr.get_power_segment_side(1, 0, [2, 0, 0]) == 0
    assert tr.get_power_segment_side(0, 1, [3, 0, 0]) == -1
    with pytest.raises(ValueError, match="collinear"):
        tr.get_power_segment_side(0, 1, [1, 1, 0])
    assert tr.insert([1, 0, 0], 0) == 2
    with pytest.raises(ValueError, match="adjacent"):
        tr.get_power_segment_side(0, 1, [1, 0, 0])


def test_weighted_side_and_dual_distinct_from_unweighted_geometry():
    tr = RegularTriangulation3(TET, [0, 0.5, 0, 0])
    assert tr.get_power_sphere_side([0, 1, 2, 3], [0.25, 0.5, 0.5]) == 1
    assert tr.get_power_sphere_side([0, 1, 2, 3], [1, 0, 0], 0.5) == 0
    assert tr.get_power_sphere_side([0, 1, 2, 3], [5, 5, 5]) == -1
    assert tr.get_power_circle_side([0, 1, 2], [0.25, 0.5, 0]) == 1
    assert tr.get_power_circle_side([0, 1, 2], [1, 0, 0], 0.5) == 0
    assert tr.get_power_circle_side([0, 1, 2], [5, 5, 0]) == -1
    np.testing.assert_allclose(tr.get_dual_cell([0, 1, 2, 3]), [0.25, 0.5, 0.5])
    kind, data = tr.get_dual_facet([0, 1, 2])
    assert kind == "ray"
    np.testing.assert_allclose(data, [[0.25, 0.5, 0.5], [0, 0, -1]])


def test_regular_conflict_path_hides_low_weight_queries():
    tr = RegularTriangulation3(TET, [0, 0, 0, 0])
    cells, facets, internal = tr.get_conflicts([0.2, 0.2, 0.2], 2)
    assert set(cells[0].tolist()) == {0, 1, 2, 3}
    assert facets.shape == (4, 3) and internal.shape == (0, 3)
    assert all(len(rows) == 0 for rows in tr.get_conflicts([0.2, 0.2, 0.2], -100))
    assert tr.get_hidden_vertices().tolist() == []
    with pytest.raises(ValueError, match="repeat"):
        tr.get_conflicts([0, 0, 0], 0)
