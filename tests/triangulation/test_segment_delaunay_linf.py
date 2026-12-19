import numpy as np
import pytest

from sindre_cgal.segment_delaunay import SegmentDelaunayGraph2


def _linf_piece_min(queries, a, b):
    """独立数值 oracle：凸分段线性距离只在端点或斜率切换处取极小。"""
    d = a - queries[:, None, :]
    v = b - a
    x, y = d[..., 0], d[..., 1]
    u, w = v[:, 0], v[:, 1]
    best = np.minimum(np.max(np.abs(d), axis=2), np.max(np.abs(d + v), axis=2))
    for numerator, denominator in ((x, u), (y, w), (x-y, u-w), (x+y, u+w)):
        t = np.clip(-numerator / np.where(denominator != 0., denominator, 1.), 0., 1.)
        cost = np.maximum(np.abs(x+t*u), np.abs(y+t*w))
        best = np.where(denominator != 0., np.minimum(best, cost), best)
    return best


def test_metric_changes_the_winner_from_point_to_segment():
    point = [[3, 0]]
    segment = [[[2, 3], [3, 2]]]
    euclidean = SegmentDelaunayGraph2(points=point, segments=segment)
    linf = SegmentDelaunayGraph2(points=point, segments=segment, metric="linf")
    es, *_ = euclidean.get_sites()
    ls, *_ = linf.get_sites()
    np.testing.assert_array_equal(es, ls)
    np.testing.assert_array_equal(es[euclidean.get_nearest([[0, 0]])], [[3, 0, 3, 0]])
    np.testing.assert_array_equal(ls[linf.get_nearest([[0, 0]])], [[2, 3, 3, 2]])


def test_implicit_endpoint_and_shared_source_ids_are_preserved_in_both_metrics():
    p = [[0, 0], [0, 0], [4, 0]]
    s = [[[0, 0], [2, 3]], [[2, 3], [0, 0]], [[2, 3], [5, 4]]]
    euclidean = SegmentDelaunayGraph2(p, s, metric="euclidean")
    linf = SegmentDelaunayGraph2(p, s, metric="linf")
    for a, b in zip(euclidean.get_sites(), linf.get_sites()):
        np.testing.assert_array_equal(a, b)
    sites, off, origin = linf.get_sites()
    assert origin[off[0]:off[1]].tolist() == [0, 1, 3, 4]
    got = sites[linf.get_nearest([[-2, -1], [1, 1.5], [2, 3], [4, 0]])]
    assert np.all(np.diag(_linf_piece_min(np.array([[-2, -1], [1, 1.5], [2, 3], [4, 0]]),
                                                       got[:, :2], got[:, 2:])) <= [2, 0, 0, 0])


def test_strict_linf_winner_differs_for_only_point_sites():
    g = SegmentDelaunayGraph2([[3, 0], [2.5, 2.5]], metric="linf")
    sites, _, _ = g.get_sites()
    np.testing.assert_array_equal(sites[g.get_nearest([[0, 0]])], [[2.5, 2.5, 2.5, 2.5]])
    np.testing.assert_array_equal(g.get_edges(), [[0, 1]])


def test_collinear_axis_aligned_segments_and_ties():
    p = np.array([[0., 0.], [8, 0], [0, 7]])
    s = np.array([[[2., 0], [4, 0]], [[4, 0], [6, 0]], [[0, 4], [4, 4]]])
    q = np.array([[0., 0.], [5, 0], [3.25, 4], [3., 1.], [6., 8.], [2., 2.]])
    graph = SegmentDelaunayGraph2(p, s, metric="linf")
    sites, off, _ = graph.get_sites()
    d = _linf_piece_min(q, sites[:, :2], sites[:, 2:])
    np.testing.assert_array_equal(d[np.arange(len(q)), graph.get_nearest(q)], [0, 0, 0, 1, 4, 2])
    assert off.shape == (len(sites)+1,)


def test_random_bounded_queries_against_exhaustive_linf_oracle():
    rng = np.random.default_rng(8733)
    centers = np.indices((12, 13)).reshape(2, -1).T * 3
    seg = centers[:, None, :] + rng.uniform(-1., 1., size=(len(centers), 2, 2))
    points = centers + [1.1, -1.1]
    queries = rng.uniform(-8, 45, (2500, 2))
    graph = SegmentDelaunayGraph2(points, seg, metric="linf")
    sites, _, _ = graph.get_sites()
    distances = _linf_piece_min(queries, sites[:, :2], sites[:, 2:])
    chosen = graph.get_nearest(queries)
    np.testing.assert_allclose(distances[np.arange(len(queries)), chosen], distances.min(axis=1),
                               rtol=1e-12, atol=1e-13)
    edges = graph.get_edges()
    assert edges.dtype == np.int32 and edges.max() < len(sites)
    assert np.all(edges[:, 0] < edges[:, 1])
    np.testing.assert_array_equal(edges, np.unique(edges, axis=0))


@pytest.mark.parametrize("metric", ["linf", "euclidean"])
def test_identical_preflight_and_empty_contract(metric):
    with pytest.raises(ValueError):
        SegmentDelaunayGraph2(segments=[[[0, 0], [4, 4]], [[0, 4], [4, 0]]], metric=metric)
    with pytest.raises(ValueError):
        SegmentDelaunayGraph2([[2, 0]], [[[0, 0], [4, 0]]], metric=metric)
    g = SegmentDelaunayGraph2(metric=metric)
    np.testing.assert_array_equal(g.get_nearest([[1, 1]]), [-1])
    assert g.get_sites()[0].shape == (0, 4) and g.get_edges().shape == (0, 2)


def test_invalid_metric_rejected():
    with pytest.raises(ValueError):
        SegmentDelaunayGraph2([[0, 0]], metric="l1")


def test_exact_rational_distance_oracle_for_nonsymmetric_sites():
    from fractions import Fraction

    points = [[0, 0], [11, 0], [3, 9]]
    segments = [[[2, 4], [6, 7]], [[7, 5], [8, 1]], [[0, 7], [1, 4]]]
    graph = SegmentDelaunayGraph2(points, segments, metric="linf")
    sites, _, _ = graph.get_sites()
    qs = [(x, y) for x in range(-1, 13) for y in range(-2, 12)]

    def exact_linf(q, site):
        a, b, c, d = map(int, site)
        x, y, u, v = a-q[0], b-q[1], c-a, d-b
        candidates = [Fraction(0), Fraction(1)]
        for n, den in ((x, u), (y, v), (x-y, u-v), (x+y, u+v)):
            if den:
                t = Fraction(-n, den)
                if 0 < t < 1:
                    candidates.append(t)
        return min(max(abs(x+t*u), abs(y+t*v)) for t in candidates)

    for q, selected in zip(qs, graph.get_nearest(qs)):
        found = exact_linf(q, sites[selected])
        assert found == min(exact_linf(q, site) for site in sites)
