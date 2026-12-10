"""对照穷举基准验证平面优化，检查锥形图原始索引。"""
from itertools import combinations

import numpy as np
import pytest

from compas_cgal.planar_optimization import get_largest_empty_rectangle
from compas_cgal.planar_optimization import get_maximum_inscribed_polygon
from compas_cgal.spanners import get_cone_graph


HULL = np.array([[0, 0], [5, 0], [7, 2], [5, 6], [2, 7], [-2, 5], [-3, 2]])


def score(poly, objective):
    next_ = np.roll(poly, -1, axis=0)
    if objective == "area":
        return abs(np.sum(poly[:, 0] * next_[:, 1] - poly[:, 1] * next_[:, 0])) / 2
    return np.linalg.norm(poly - next_, axis=1).sum()


@pytest.mark.parametrize("objective", ["area", "perimeter"])
@pytest.mark.parametrize("k", [3, 4, 6, 7])
def test_inscribed_matches_exhaustive(objective, k):
    rows = np.vstack((HULL[[3, 6, 1, 0, 5, 4, 2]], [[1, 1], [0, 0]]))
    inds = get_maximum_inscribed_polygon(rows, k, objective=objective)
    assert inds.shape == (k,)
    assert len(set(inds)) == k
    assert (inds < 7).all()
    assert score(rows[inds], objective) == pytest.approx(
        max(score(np.array(part), objective) for part in combinations(HULL, k))
    )


def test_empty_rectangle_matches_exhaustive():
    points = np.array([[6., 1.], [1., 8.], [9., 5.], [5., 9.], [6., 1.], [0., 4.]])
    box = get_largest_empty_rectangle(points, [[0, 0], [10, 10]])
    assert not np.any(np.all((box[0] < points) & (points < box[1]), axis=1))
    best = max(
        ((x1 - x0) * (y1 - y0))
        for x0, x1 in combinations(sorted({0, 10, *points[:, 0]}), 2)
        for y0, y1 in combinations(sorted({0, 10, *points[:, 1]}), 2)
        if not np.any(np.all(([x0, y0] < points) & (points < [x1, y1]), axis=1))
    )
    assert np.prod(box[1] - box[0]) == pytest.approx(best)
    np.testing.assert_equal(get_largest_empty_rectangle(np.empty((0, 2)), [[0, 0], [10, 10]]), [[0, 0], [10, 10]])


@pytest.mark.parametrize("bad", [[[0, 0], [1, 0], [2, 0]], [[0, 0], [1, 0], [float("nan"), 1]]])
def test_rejects_invalid_hull(bad):
    with pytest.raises(ValueError):
        get_maximum_inscribed_polygon(bad, 3)


def test_rectangle_invalid_domain():
    with pytest.raises(ValueError, match="outside"):
        get_largest_empty_rectangle([[5, 7]], [[0, 0], [6, 6]])
    with pytest.raises(ValueError, match="bounds"):
        get_largest_empty_rectangle([[5, 7]], [[0, 0], [0, 6]])


@pytest.mark.parametrize("method", ["theta", "yao"])
def test_cone_graphs_partition_and_weight(method):
    pts = np.random.default_rng(781).random((34, 2))
    opts = dict(method=method, cones=8, direction=(3, -2))
    edges, lengths = get_cone_graph(pts, **opts)
    pairs = list(map(tuple, edges))
    assert pairs == sorted(set(pairs))
    assert np.all(edges[:, 0] < edges[:, 1])
    assert set(edges.ravel()) == set(range(len(pts)))
    np.testing.assert_allclose(lengths, np.linalg.norm(pts[edges[:, 0]] - pts[edges[:, 1]], axis=1))
    subsets = [
        set(map(tuple, get_cone_graph(pts, selection=selection, **opts)[0]))
        for selection in ("even", "odd")
    ]
    assert set(pairs) == set.union(*subsets)


@pytest.mark.parametrize("method", ["theta", "yao"])
def test_cone_graph_tiny_inputs(method):
    edges, lengths = get_cone_graph([[2, 3], [-1, -1]], method=method, cones=2)
    np.testing.assert_equal(edges, [[0, 1]])
    np.testing.assert_equal(lengths, [5])
    edges, lengths = get_cone_graph([[0, 0]], method=method)
    assert edges.shape == (0, 2) and lengths.shape == (0,)


@pytest.mark.parametrize("kwargs", [{"cones": 1}, {"direction": (0, 0)}, {"selection": "other"}])
def test_cone_graph_invalid_options(kwargs):
    with pytest.raises(ValueError):
        get_cone_graph(HULL, **kwargs)


def test_cone_graph_rejects_ambiguity():
    with pytest.raises(ValueError, match="Coincident"):
        get_cone_graph([[0, 0], [0, 0]])


@pytest.mark.parametrize("method", ["theta", "yao"])
def test_cone_graph_matches_direct_search(method):
    points = np.random.default_rng(19).random((18, 2))
    width = 2 * np.pi / 6
    actual = set(map(tuple, get_cone_graph(points, method=method)[0]))
    expected = set()
    for i, origin in enumerate(points):
        offsets = points - origin
        angles = np.mod(np.arctan2(offsets[:, 1], offsets[:, 0]), 2 * np.pi)
        for cone in range(6):
            select = (angles >= cone * width) & (angles < (cone + 1) * width)
            select[i] = False
            choices = np.flatnonzero(select)
            if len(choices):
                if method == "theta":
                    axis = np.array([np.cos((cone + 0.5) * width), np.sin((cone + 0.5) * width)])
                    distance = offsets[choices] @ axis
                else:
                    distance = np.linalg.norm(offsets[choices], axis=1)
                j = choices[distance.argmin()]
                expected.add((min(i, j), max(i, j)))
    assert actual == expected
