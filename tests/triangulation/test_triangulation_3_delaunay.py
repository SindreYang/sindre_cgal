"""覆盖有状态 Delaunay 的更新、最近点、侧判定、冲突腔及原生对偶。"""

import numpy as np
import pytest

from sindre_cgal.triangulation_3 import DelaunayTriangulation3

TET = np.vstack((np.zeros(3), np.eye(3)))


def test_updates_retain_ids_and_no_implicit_collapsing():
    tr = DelaunayTriangulation3(TET)
    a = tr.insert([0.1, 0.1, 0.1])
    assert a == 4 and tr.insert([0.1, 0.1, 0.1]) == a
    assert tr.get_nearest_vertex([0.1, 0.1, 0.1]) == a
    with pytest.raises(ValueError, match="collide"):
        tr.move(a, TET[0])
    tr.move(a, [0.2, 0.2, 0.2])
    assert tr.get_nearest_vertex([0.2, 0.2, 0.2]) == a
    tr.remove(a)
    assert a not in tr.get_finite_cells()
    assert tr.insert([0.2, 0.2, 0.2]) == 5
    with pytest.raises(ValueError, match="non-visible"):
        tr.remove(a)
    assert DelaunayTriangulation3(np.empty((0, 3))).get_nearest_vertex([0, 0, 0]) is None


def test_native_circumside_computes_sphere_and_planar_circle():
    tr = DelaunayTriangulation3(TET)
    assert tr.get_circumsphere_side([0, 1, 2, 3], [0.5, 0.5, 0.5]) == 1
    assert tr.get_circumsphere_side([0, 1, 2, 3], [1, 1, 1]) == 0
    assert tr.get_circumsphere_side([0, 1, 2, 3], [4, 4, 4]) == -1
    for triangulation in (tr, DelaunayTriangulation3(TET[:3])):
        assert triangulation.get_circumcircle_side([0, 1, 2], [0.5, 0.5, 0]) == 1
        assert triangulation.get_circumcircle_side([0, 1, 2], [1, 1, 0]) == 0
        assert triangulation.get_circumcircle_side([0, 1, 2], [4, 4, 0]) == -1
        with pytest.raises(ValueError, match="coplanar"):
            triangulation.get_circumcircle_side([0, 1, 2], [0.5, 0.5, 1])
    with pytest.raises(ValueError, match="distinct"):
        tr.get_circumsphere_side([0, 1, 2, 2], [0, 0, 0])


def test_native_conflicts_without_editing_cells():
    tr = DelaunayTriangulation3(TET)
    cells, boundary, inner = tr.get_conflicts([0.2, 0.2, 0.2])
    assert set(cells[0]) == {0, 1, 2, 3}
    assert boundary.shape == (4, 3) and inner.shape == (0, 3)
    assert len(tr.get_finite_cells()) == 1
    with pytest.raises(ValueError, match="repeat"):
        tr.get_conflicts([0, 0, 0])


def test_native_circumcenter_hull_ray_and_planar_dual():
    tr = DelaunayTriangulation3(TET)
    np.testing.assert_allclose(tr.get_dual_cell([0, 1, 2, 3]), [0.5, 0.5, 0.5])
    kind, geometry = tr.get_dual_facet([0, 1, 2])
    assert kind == "ray"
    np.testing.assert_allclose(geometry, [[0.5, 0.5, 0.5], [0, 0, -1]])

    planar = DelaunayTriangulation3(TET[:3])
    kind, geometry = planar.get_dual_facet([0, 1, 2])
    assert kind == "point"
    np.testing.assert_allclose(geometry, [[0.5, 0.5, 0]])
