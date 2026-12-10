"""精确半空间投影的解析解、稀疏证书和拒绝行为。"""

import numpy as np
import pytest

from sindre_cgal.halfspace_projection import project_points_to_halfspaces as project


def test_rotated_wedge_queries():
    points = [[2, 0], [-2, -2], [0, 3], [1, 1]]
    normals = [[1, 1], [1, -1]]
    projected, distances, offsets, rows = project(points, normals, [0, 0])
    np.testing.assert_allclose(projected, [[0, 0], [-2, -2], [-1.5, 1.5], [0, 0]])
    np.testing.assert_allclose(distances, [2, 0, np.sqrt(4.5), np.sqrt(2)])
    np.testing.assert_array_equal(offsets, [0, 2, 2, 3, 4])
    np.testing.assert_array_equal(rows, [0, 1, 0, 0])
    assert offsets.dtype == rows.dtype == np.int32
    assert projected.dtype == distances.dtype == np.float64


def test_unbounded_lower_dimensional_slice():
    normals = [[3, 0, 0], [-3, 0, 0], [0, -1, 0]]
    p, d, offsets, rows = project([[1, -2, 5], [0, 4, -2]], normals, [1, -1, 0])
    np.testing.assert_allclose(p, [[1 / 3, 0, 5], [1 / 3, 4, -2]])
    np.testing.assert_allclose(d, [np.hypot(2 / 3, 2), 1 / 3])
    np.testing.assert_array_equal(offsets, [0, 2, 3])
    np.testing.assert_array_equal(rows, [0, 2, 1])


def test_redundant_boundary_has_no_positive_multiplier_for_inside_query():
    p, d, offsets, rows = project([[0, 2], [3, 2]], [[1, 0], [3, 0], [0, 1]], [0, 0, 2])
    np.testing.assert_array_equal(p, [[0, 2], [0, 2]])
    np.testing.assert_array_equal(d, [0, 3])
    np.testing.assert_array_equal(offsets, [0, 0, 1])
    assert rows[0] in {0, 1}


def test_three_dimensional_box_analytic():
    rng = np.random.default_rng(66)
    q = rng.normal(size=(25, 3))
    target = np.clip(q, -.25, .25)
    normal = np.vstack((np.eye(3), -np.eye(3)))
    p, d, offsets, rows = project(q, normal, [.25] * 6)
    np.testing.assert_allclose(p, target)
    np.testing.assert_allclose(d, np.linalg.norm(target-q, axis=1))
    for i in range(len(q)):
        active = rows[offsets[i]:offsets[i+1]]
        np.testing.assert_array_equal(active, np.flatnonzero(normal @ q[i] > .25))


@pytest.mark.parametrize("exponent", [-1000, 1000])
def test_extreme_binary_scales(exponent):
    x = 2.0**exponent
    p, d, _, _ = project([[x, x]], [[x, 0], [0, x]], [0, 0])
    np.testing.assert_array_equal(p, [[0, 0]])
    assert d[0] / x == pytest.approx(np.sqrt(2))


def test_bisect_at_nonrepresentable_projection_and_tiny_separation():
    q = np.float64(1 / 3)
    with pytest.raises(OverflowError, match="coincide"):
        project([[q, 0]], [[-3, 0]], [-1])


@pytest.mark.parametrize("queries", [np.empty((0, 2)), [[0., 0.]]])
def test_ulp_infeasibility_and_empty_queries(queries):
    with pytest.raises(ValueError, match="intersection is empty"):
        project(queries, [[1, 0], [-1, 0]], [1, -np.nextafter(1., 2.)])


def test_empty_constraints_and_empty_queries():
    p, d, offsets, rows = project([[1, -3]], np.empty((0, 2)), [])
    np.testing.assert_array_equal(p, [[1, -3]])
    np.testing.assert_array_equal(d, [0])
    np.testing.assert_array_equal(offsets, [0, 0])
    assert not rows.size
    p, d, offsets, rows = project(np.empty((0, 3)), [[1, 0, 0]], [2])
    assert p.shape == (0, 3)
    assert not d.size and not rows.size
    np.testing.assert_array_equal(offsets, [0])


@pytest.mark.parametrize("point, normal, offsets", [
    ([[0, 0]], [[0, 0]], [1]),
    ([[0, 0]], [[1, 0]], [0, 0]),
    ([[0, np.nan]], [[1, 0]], [0]),
    ([[0, 0]], [[1, np.inf]], [0]),
    ([[0, 0]], [[1, 0]], [np.inf]),
    ([[0, 0, 0, 0]], [[1, 0, 0, 0]], [0]),
    ([[0, 0, 0]], [[1, 0]], [0]),
    ([[0j, 0]], [[1, 0]], [0]),
])
def test_reject_invalid_inputs(point, normal, offsets):
    with pytest.raises(ValueError):
        project(point, normal, offsets)


def test_distance_too_large_even_when_projection_itself_representable():
    x = np.finfo(np.float64).max
    with pytest.raises(OverflowError, match="Distance"):
        project([[x, x]], [[1, 0], [0, 1]], [0, 0])
