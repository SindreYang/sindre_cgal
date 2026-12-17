import numpy as np
import pytest

from sindre_cgal.alpha_shape import AlphaShape2D
from sindre_cgal.alpha_shape import AlphaTriangulation2D


def face_keys(matrix):
    return set(map(tuple, np.sort(matrix, axis=1)))


def test_alpha_uses_typed_external_native_delaunay_topology_without_consuming_it():
    points = np.array([[0, 0], [2, 0], [2, 2], [0, 2], [0.25, 1]], dtype=float)
    source = AlphaTriangulation2D(points)
    expected = face_keys(source.get_triangulation())
    assert len(expected) == 4
    points[:] = float("nan")  # 坐标数组不是事后重建的输入。
    a = AlphaShape2D.from_triangulation(source)
    b = AlphaShape2D.from_triangulation(source)
    assert face_keys(a.get_triangulation()) == expected == face_keys(b.get_triangulation())
    assert face_keys(source.get_triangulation()) == expected
    np.testing.assert_array_equal(a.get_critical_alphas(), b.get_critical_alphas())
    a.rebuild([[0, 0], [1, 0], [0, 1]])
    assert face_keys(source.get_triangulation()) == expected
    with pytest.raises(TypeError):
        AlphaShape2D.from_triangulation(source.get_triangulation())


def test_weighted_external_alpha_keeps_power_shift_and_native_hidden_sites():
    points = [[0, 0], [2, 0], [2, 2], [0, 2], [1, 1]]
    weights = [7, 7, 7, 7, -100]
    state = AlphaTriangulation2D(points, weights=weights)
    shape = AlphaShape2D.from_triangulation(state)
    baseline = AlphaShape2D(points, weights=weights)
    assert face_keys(shape.get_triangulation()) == face_keys(state.get_triangulation())
    np.testing.assert_array_equal(shape.get_hidden_vertices(), [4])
    np.testing.assert_array_equal(baseline.get_hidden_vertices(), [4])
    np.testing.assert_array_equal(shape.get_critical_alphas(), baseline.get_critical_alphas())
    np.testing.assert_array_equal(
        shape.classify_simplices([[4]], 20),
        baseline.classify_simplices([[4]], 20),
    )
    assert shape.classify_simplices([[4]], 20).tolist() == [0]
    assert all(4 not in face for face in state.get_triangulation())
    with pytest.raises(ValueError):
        AlphaShape2D.from_triangulation(AlphaTriangulation2D([[0, 0], [1, 0], [2, 0]]))
