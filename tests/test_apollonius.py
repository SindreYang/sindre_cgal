import numpy as np
import pytest

from compas_cgal.apollonius import ApolloniusGraph2


def test_nearest_is_additively_weighted():
    # q=(0,0) 离第 0 站点中心更近，但按加性权重，第 1 站点更近。
    graph = ApolloniusGraph2([[1, 0, .1], [3, 2, 2.8], [0, 9, 0]])
    np.testing.assert_array_equal(graph.get_nearest([[0, 0], [1, 0], [0, 9]]), [1, 0, 2])
    np.testing.assert_array_equal(graph.get_visible_indices(), [0, 1, 2])
    assert [0, 1] in graph.get_edges().tolist()


def test_unweighted_triangle_adjacencies():
    graph = ApolloniusGraph2([[0, 0, 0], [2, 1, 0], [1, 3, 0]])
    np.testing.assert_array_equal(graph.get_edges(), [[0, 1], [0, 2], [1, 2]])


def test_additive_is_not_power_geometry():
    # q 到圆盘 0、1 的有符号距离分别是 1 和 1.5；
    # 相比之下，q 位于两圆外且其 power 值为 19 和 2.25。
    graph = ApolloniusGraph2([[10, 0, 9], [1.5, 0, 0]])
    np.testing.assert_array_equal(graph.get_nearest([[0, 0]]), [0])


def test_nested_disks_duplicate_representative_and_input_independence():
    disks = np.array([[0, 0, 1], [0, 0, 3], [.25, 0, 2], [0, 0, 3], [8, 0, 1]])
    graph = ApolloniusGraph2(disks)
    disks[:] = 0
    np.testing.assert_array_equal(graph.get_visible_indices(), [1, 4])
    np.testing.assert_array_equal(graph.get_hidden_indices(), [0, 2, 3])
    np.testing.assert_array_equal(graph.get_edges(), [[1, 4]])
    np.testing.assert_array_equal(graph.get_nearest([[0, 0], [10, 0]]), [1, 4])


@pytest.mark.parametrize("n", [0, 1, 2, 5])
def test_collinear_zero_weights_and_empty(n):
    x = np.arange(n, dtype=float)
    graph = ApolloniusGraph2(np.c_[x, np.zeros(n), np.zeros(n)])
    np.testing.assert_array_equal(graph.get_visible_indices(), np.arange(n))
    assert graph.get_hidden_indices().shape == (0,)
    assert graph.get_nearest(np.empty((0, 2))).shape == (0,)
    result = graph.get_nearest([[1.1, 1]])
    np.testing.assert_array_equal(result, [min(1, n - 1)])
    assert result.dtype == np.int32
    if n < 2:
        assert graph.get_edges().shape == (0, 2)
    else:
        np.testing.assert_array_equal(graph.get_edges(), np.c_[x[:-1], x[1:]])


def test_random_nearest_against_all_original_disks():
    rng = np.random.default_rng(90210)
    disks = rng.uniform([0, 0, 0], [10, 10, 2], size=(320, 3))
    q = rng.uniform(-10, 20, size=(1300, 2))
    graph = ApolloniusGraph2(disks)
    baseline = np.linalg.norm(q[:, None, :] - disks[None, :, :2], axis=2) - disks[None, :, 2]
    np.testing.assert_array_equal(graph.get_nearest(q), baseline.argmin(axis=1))
    v, h = graph.get_visible_indices(), graph.get_hidden_indices()
    assert len(v) > 3 and len(h) > 3
    np.testing.assert_array_equal(np.sort(np.r_[v, h]), np.arange(len(disks)))
    e = graph.get_edges()
    assert np.isin(e, v).all()
    assert (e[:, 0] < e[:, 1]).all()
    np.testing.assert_array_equal(e, np.unique(e, axis=0))


@pytest.mark.parametrize("disks", [
    [0, 0, 0], [[0, 0]], [[0, np.inf, 0]], [[0, 0, np.nan]],
])
def test_invalid_disks(disks):
    with pytest.raises(ValueError):
        ApolloniusGraph2(disks)


def test_negative_weights_preserve_common_offset_invariance():
    sites = np.array([[4., 1., -3.], [1., 2., -9.], [-3., 0., -1.]])
    queries = np.array([[0., 0.], [1., 2.], [4., 1.], [10., 0.], [-3., 0.]])
    a = ApolloniusGraph2(sites)
    b = ApolloniusGraph2(sites + [0, 0, 11])
    np.testing.assert_array_equal(a.get_nearest(queries), b.get_nearest(queries))
    np.testing.assert_array_equal(a.get_edges(), b.get_edges())
    np.testing.assert_array_equal(a.get_hidden_indices(), b.get_hidden_indices())


def test_invalid_queries():
    graph = ApolloniusGraph2(np.empty((0, 3)))
    with pytest.raises(ValueError):
        graph.get_nearest([[0, 0, 0]])
    with pytest.raises(ValueError):
        graph.get_nearest([[np.nan, 0]])
