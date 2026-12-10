import numpy as np
import pytest

from compas_cgal.segment_delaunay import SegmentDelaunayGraph2


def test_segment_body_and_endpoints_are_distinct_diagram_sites():
    graph = SegmentDelaunayGraph2(segments=[[[0, 0], [4, 0]]])
    sites, offsets, refs = graph.get_sites()
    np.testing.assert_array_equal(sites, [[0, 0, 0, 0], [0, 0, 4, 0], [4, 0, 4, 0]])
    np.testing.assert_array_equal(offsets, [0, 1, 2, 3])
    np.testing.assert_array_equal(refs, [0, 0, 0])
    np.testing.assert_array_equal(graph.get_nearest([[-2, 1], [2, 1], [5, 1]]), [0, 1, 2])
    edges = graph.get_edges().tolist()
    assert [0, 1] in edges and [1, 2] in edges


def test_shared_origins_duplicate_segments_and_duplicate_points():
    points = np.array([[1., 1.], [1., 1.], [0., 3.]])
    segments = np.array([[[1., 1.], [3., 1.]], [[1., 3.], [1., 1.]], [[3., 1.], [1., 1.]]])
    graph = SegmentDelaunayGraph2(points, segments)
    points[:] = -1
    segments[:] = -1
    sites, offsets, refs = graph.get_sites()
    sources = {tuple(s): refs[offsets[i]:offsets[i+1]].tolist() for i, s in enumerate(sites)}
    assert sources[(1, 1, 1, 1)] == [0, 1, 3, 4, 5]
    assert sources[(1, 1, 3, 1)] == [3, 5]
    assert sources[(1, 1, 1, 3)] == [4]
    assert sources[(0, 3, 0, 3)] == [2]
    assert len(sites) == 6


@pytest.mark.parametrize("points, segments", [
    (None, [[[0, 0], [2, 2]], [[2, 0], [0, 2]]]),
    (None, [[[0, 0], [3, 0]], [[1, 0], [4, 0]]]),
    (None, [[[0, 0], [3, 0]], [[0, 0], [2, 0]]]),
    (None, [[[0, 0], [4, 0]], [[2, 0], [2, 4]]]),
    ([[2, 0]], [[[0, 0], [4, 0]]]),
    (None, [[[1, 1], [1, 1]]]),
    (None, [[[1, np.nan], [1, 1]]]),
    ([[1, np.inf]], None),
    (None, [[1, 1], [2, 2]]),
    ([1, 1], None),
])
def test_reject_nonconforming_data(points, segments):
    with pytest.raises(ValueError):
        SegmentDelaunayGraph2(points, segments)


def test_empty_and_single_point():
    graph = SegmentDelaunayGraph2()
    sites, offsets, refs = graph.get_sites()
    assert sites.shape == (0, 4) and refs.shape == (0,)
    np.testing.assert_array_equal(offsets, [0])
    assert graph.get_edges().shape == (0, 2)
    np.testing.assert_array_equal(graph.get_nearest([[0, 0]]), [-1])
    assert graph.get_nearest(np.empty((0, 2))).shape == (0,)
    graph = SegmentDelaunayGraph2([[4, 0]])
    np.testing.assert_array_equal(graph.get_nearest([[0, 0]]), [0])
    with pytest.raises(ValueError):
        graph.get_nearest([[np.inf, 0]])


def test_collinear_points_and_segments():
    graph = SegmentDelaunayGraph2([[1, 0], [8, 0]], [[[2, 0], [4, 0]], [[4, 0], [6, 0]]])
    sites, _, _ = graph.get_sites()
    out = sites[graph.get_nearest([[2.5, 1], [3.5, 8], [5, -1], [7.8, 4]])]
    np.testing.assert_array_equal(out, [[2, 0, 4, 0], [2, 0, 4, 0], [4, 0, 6, 0], [8, 0, 8, 0]])


def _distance_matrix(query, a, b):
    start = query[:, None, :] - a
    v = b - a
    denom = np.sum(v*v, axis=1)
    t = np.sum(start*v, axis=2) / np.where(denom == 0, 1., denom)
    return np.sum((start - np.clip(t[..., None], 0, 1)*v)**2, axis=2)


def test_random_site_queries_match_exhaustive_distance():
    rng = np.random.default_rng(83)
    # 单元之间有间隙，保留复杂分布但没有未拆分交点。
    centers = np.indices((12, 13)).reshape(2, -1).T * 3
    segments = centers[:, None, :] + rng.uniform(-1, 1, size=(len(centers), 2, 2))
    points = centers + [1.15, -1.15]
    graph = SegmentDelaunayGraph2(points, segments)
    sites, offsets, refs = graph.get_sites()
    assert len(sites) == len(points) + 3*len(segments)
    assert offsets[-1] == len(refs) and np.all(np.diff(offsets) >= 1)
    query = rng.uniform(-1, 40, size=(1800, 2))
    chosen = graph.get_nearest(query)
    got = _distance_matrix(query, sites[:, :2], sites[:, 2:])[np.arange(len(query)), chosen]
    expected = _distance_matrix(
        query, np.vstack([points, segments[:, 0]]), np.vstack([points, segments[:, 1]]),
    ).min(axis=1)
    np.testing.assert_allclose(got, expected, rtol=1e-12, atol=1e-14)
    edges = graph.get_edges()
    assert np.all(edges[:, 0] < edges[:, 1]) and edges.max() < len(sites)
    np.testing.assert_array_equal(edges, np.unique(edges, axis=0))
