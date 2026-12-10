"""显式几何图连通分组的独立真值与极端尺度回归。"""

from fractions import Fraction

import numpy as np
import pytest

from sindre_cgal.edge_threshold_components import get_edge_threshold_components


def oracle(vertices, edges, r):
    q = [[Fraction(float(x)) for x in p] for p in vertices]
    r2 = Fraction(float(r))**2
    adjacent = [[] for _ in vertices]
    for a, b in edges:
        if sum((x-y)**2 for x, y in zip(q[a], q[b])) <= r2:
            adjacent[a].append(b)
            adjacent[b].append(a)
    labels = [-1]*len(q)
    sizes = [0]*len(q)
    for start in range(len(q)):
        if labels[start] != -1:
            continue
        todo, component = [start], []
        labels[start] = start
        while todo:
            v = todo.pop()
            component.append(v)
            for b in adjacent[v]:
                if labels[b] == -1:
                    labels[b] = start
                    todo.append(b)
        for v in component:
            sizes[v] = len(component)
    return labels, sizes


def test_explicit_edges_not_spatial_nearest_neighbors_and_transitivity():
    p = [[0, 0], [1, 0], [2, 0], [2, 0], [1.01, 0]]
    e = [[2, 1], [1, 0], [2, 1], [0, 0]]
    labels, sizes = get_edge_threshold_components(p, e, 1)
    assert labels.dtype == sizes.dtype == np.int32
    assert labels.tolist() == [0, 0, 0, 3, 4]
    assert sizes.tolist() == [3, 3, 3, 1, 1]


def test_coincident_sites_merge_only_on_provided_edge():
    p = [[1, 2], [1, 2], [1, 2], [2, 2]]
    labels, sizes = get_edge_threshold_components(p, [[1, 2], [2, 3]], 0)
    assert labels.tolist() == [0, 1, 1, 3]
    assert sizes.tolist() == [1, 2, 2, 1]


@pytest.mark.parametrize("dim", [2, 3])
def test_batch_radii_match_bfs_oracle_and_single_mode(dim):
    rng = np.random.default_rng(49+dim)
    p = rng.integers(-25, 26, size=(110, dim)).astype(float)
    e = rng.integers(0, len(p), size=(500, 2))
    p.setflags(write=False)
    e.setflags(write=False)
    r = np.array([5., 18., 0., 15., 6., 40., 18., 1.3])
    actual = get_edge_threshold_components(p, e, r)
    flipped = get_edge_threshold_components(p, e[::-1, ::-1], r)
    for i, threshold in enumerate(r):
        labels, sizes = oracle(p, e, threshold)
        assert actual[0][i].tolist() == labels and actual[1][i].tolist() == sizes
        np.testing.assert_array_equal(actual[0][i], flipped[0][i])
        np.testing.assert_array_equal(actual[1][i], flipped[1][i])
        single = get_edge_threshold_components(p, e, threshold)
        np.testing.assert_array_equal(actual[0][i], single[0])
        np.testing.assert_array_equal(actual[1][i], single[1])


def test_distance_boundary_is_exact_and_scale_robust():
    δ = np.nextafter(0., 1.)
    h = np.finfo(float).max
    p = [[0, 0], [1, δ], [-1, 0], [h, 0], [-h, 0], [δ, 0]]
    e = [[0, 1], [0, 2], [3, 4], [0, 5]]
    r = [0., δ, 1., np.nextafter(1., 2.), h]
    labels, sizes = get_edge_threshold_components(p, e, r)
    assert labels[2].tolist() == [0, 1, 0, 3, 4, 0]
    assert labels[3].tolist() == [0, 0, 0, 3, 4, 0]
    assert labels[-1, 3:5].tolist() == [3, 4]
    for row, radius in enumerate(r):
        a, b = oracle(p, e, radius)
        assert labels[row].tolist() == a and sizes[row].tolist() == b


def test_empty_data_without_implicit_edges():
    a, b = get_edge_threshold_components(np.empty((0, 3)), [], [0, 1])
    assert a.shape == b.shape == (2, 0)
    a, b = get_edge_threshold_components([[0, 0], [1, 1]], [], 99)
    assert a.tolist() == [0, 1] and b.tolist() == [1, 1]
    a, b = get_edge_threshold_components([[0, 0], [1, 1]], [[0, 1]], [])
    assert a.shape == b.shape == (0, 2)


@pytest.mark.parametrize("edges", [[[0., 1.]], [[0, -1]], [[0, 2]], [[0, 1, 1]],
                                   np.array([[0, 2**63]], dtype=np.uint64)])
def test_invalid_graph_edges(edges):
    with pytest.raises(ValueError):
        get_edge_threshold_components([[0, 0], [1, 1]], edges, 1)


@pytest.mark.parametrize("radii", [-1, np.nan, np.inf, [[1, 2]]])
def test_invalid_radii(radii):
    with pytest.raises(ValueError):
        get_edge_threshold_components([[0, 0]], [], radii)


def test_invalid_coordinates():
    with pytest.raises(ValueError):
        get_edge_threshold_components([[0, np.nan]], [], 1)
    with pytest.raises(ValueError):
        get_edge_threshold_components([[0, 1, 2, 3]], [], 1)
