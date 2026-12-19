"""CGAL 平面锥图与精确/近似锥边界的覆盖。"""
import numpy as np
import pytest

from sindre_cgal.spanners import get_cone_boundaries, get_cone_graph


@pytest.mark.parametrize("exact", [False, True])
@pytest.mark.parametrize("method", ["theta", "yao"])
def test_directed_cones_preserve_arcs_and_do_not_add_reverse(method, exact):
    points = np.array([[0.1, 0.2], [0.8, 1.3]])
    options = dict(method=method, cones=6, exact=exact)
    arcs, lengths = get_cone_graph(points, directed=True, **options)
    assert set(map(tuple, arcs)) == {(0, 1), (1, 0)}
    np.testing.assert_allclose(lengths, np.linalg.norm(points[1] - points[0]))
    undirected, _ = get_cone_graph(points, **options)
    np.testing.assert_array_equal(undirected, [[0, 1]])

    # Difference of three sectors places opposite orientations in opposite parities.
    for selection in ("even", "odd"):
        one_cone_parity, _ = get_cone_graph(points, directed=True, selection=selection, **options)
        assert one_cone_parity.shape == (1, 2)


@pytest.mark.parametrize("method", ["theta", "yao"])
def test_exact_fan_directed_matches_independent_search_off_boundaries(method):
    points = np.random.default_rng(42).random((11, 2))
    axis = (3, -2)
    theta = np.arctan2(axis[1], axis[0])
    width = 2 * np.pi / 5
    expected = set()
    for i, point in enumerate(points):
        vectors = points - point
        cones = np.mod(np.arctan2(vectors[:, 1], vectors[:, 0]) - theta, 2 * np.pi) / width
        for cone in range(5):
            candidates = np.flatnonzero((cones >= cone) & (cones < cone + 1) & (np.arange(len(points)) != i))
            if not len(candidates):
                continue
            if method == "yao":
                values = np.linalg.norm(vectors[candidates], axis=1)
            else:
                angle = theta + (cone + 0.5) * width
                values = vectors[candidates] @ [np.cos(angle), np.sin(angle)]
            expected.add((i, candidates[np.argmin(values)]))
    ids, lengths = get_cone_graph(points, method=method, cones=5, direction=axis,
                                  exact=True, directed=True)
    assert set(map(tuple, ids)) == expected
    np.testing.assert_allclose(lengths, np.linalg.norm(points[ids[:, 0]] - points[ids[:, 1]], axis=1))


@pytest.mark.parametrize("cones", [4, 7, 8])
def test_approximate_cone_boundaries_start_at_requested_axis_and_rotate_ccw(cones):
    directions = get_cone_boundaries(cones, direction=(3, -2))
    angle = np.arctan2(-2, 3) + np.arange(cones) * (2 * np.pi / cones)
    np.testing.assert_allclose(directions, np.column_stack([np.cos(angle), np.sin(angle)]),
                               rtol=0, atol=8e-15)
    np.testing.assert_allclose(np.linalg.norm(directions, axis=1), 1, rtol=0, atol=2e-15)


def test_exact_quadrants_intervals_contain_analytical_values():
    expected = np.array([[1, 0], [0, 1], [-1, 0], [0, -1]])
    directions, intervals = get_cone_boundaries(4, exact=True, return_intervals=True)
    assert intervals.shape == (4, 2, 2)
    assert np.all(intervals[..., 0] <= expected)
    assert np.all(expected <= intervals[..., 1])
    np.testing.assert_array_equal(directions, expected)
    np.testing.assert_array_equal(directions, get_cone_boundaries(4, exact=True))


def test_boundaries_reject_invalid_arguments_and_inexact_certificates():
    with pytest.raises(ValueError, match="nonzero"):
        get_cone_boundaries(4, direction=(0, 0))
    with pytest.raises(ValueError, match="64"):
        get_cone_boundaries(65, exact=True)
    with pytest.raises(ValueError, match="exact=True"):
        get_cone_boundaries(6, return_intervals=True)
    with pytest.raises(TypeError, match="directed"):
        get_cone_graph([[0, 0], [1, 1]], directed=1)
