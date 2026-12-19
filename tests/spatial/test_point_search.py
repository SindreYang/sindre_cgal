import numpy as np
import pytest

from sindre_cgal.spatial import PointKDTree


SITES = [[1., 0, 0], [-1., 0, 0], [0., 0, 0], [1., 0, 0], [0., 3, 0]]


def test_nearest_and_farthest_ties_keep_original_ids():
    index = PointKDTree(SITES)
    ids, squared = index.get_neighbors([[0, 0, 0]], 3)
    np.testing.assert_array_equal(ids, [[2, 0, 1]])
    np.testing.assert_array_equal(squared, [[0, 1, 1]])
    ids, squared = index.get_neighbors([[0, 0, 0]], 3, farthest=True)
    np.testing.assert_array_equal(ids, [[4, 0, 1]])
    np.testing.assert_array_equal(squared, [[9, 1, 1]])


def test_closed_ranges_preserve_duplicate_sites():
    index = PointKDTree(SITES)
    np.testing.assert_array_equal(index.get_points_in_radius([0, 0, 0], 1), [0, 1, 2, 3])
    np.testing.assert_array_equal(index.get_points_in_radius([1, 0, 0], 0), [0, 3])
    np.testing.assert_array_equal(index.get_points_in_box([0, 0, 0], [1, 0, 0]), [0, 2, 3])


def test_empty_index_and_large_k():
    index = PointKDTree(np.empty((0, 3)))
    ids, squared = index.get_neighbors([[0, 0, 0]], 4)
    assert ids.shape == squared.shape == (1, 0)
    assert index.get_points_in_box([-1, -1, -1], [1, 1, 1]).size == 0
    assert PointKDTree(SITES).get_neighbors([[0, 0, 0]], 99)[0].shape == (1, 5)


@pytest.mark.parametrize("radius", [-1, np.inf, np.nan])
def test_radius_rejects_invalid_values(radius):
    with pytest.raises(ValueError, match="radius"):
        PointKDTree(SITES).get_points_in_radius([0, 0, 0], radius)


@pytest.mark.parametrize("farthest", [False, True])
def test_approximate_neighbors_respect_euclidean_factor_and_keep_rows(farthest):
    rng = np.random.default_rng(762)
    points = rng.normal(size=(220, 3))
    queries = rng.normal(size=(5, 3))
    k, epsilon = 18, .23
    index = PointKDTree(points)
    _, exact = index.get_neighbors(queries, k, farthest=farthest)
    rows, distance = index.get_neighbors(queries, k, farthest=farthest, epsilon=epsilon)
    expected = ((points[rows] - queries[:, None]) ** 2).sum(axis=2)
    np.testing.assert_allclose(distance, expected)
    assert all(len(set(row)) == k for row in rows)
    delta = np.diff(distance, axis=1)
    if farthest:
        assert (delta <= 0).all()
        assert (distance[:, -1] * (1 + epsilon) ** 2 >= exact[:, -1]).all()
    else:
        assert (delta >= 0).all()
        assert (distance[:, -1] <= exact[:, -1] * (1 + epsilon) ** 2).all()


def test_incremental_search_can_stop_and_keeps_owner_alive():
    import gc

    index = PointKDTree(SITES)
    forward = index.iter_neighbors([0, 0, 0])
    reverse = index.iter_neighbors([0, 0, 0], farthest=True)
    del index
    gc.collect()
    assert next(forward) == (2, 0.)
    assert next(reverse) == (4, 9.)
    assert [distance for _, distance in forward] == [1., 1., 1., 9.]
    assert [distance for _, distance in reverse] == [1., 1., 1., 0.]
    with pytest.raises(StopIteration):
        next(forward)
    assert list(PointKDTree(np.empty((0, 3))).iter_neighbors([0, 0, 0])) == []


def test_range_short_circuit_preserves_closed_boundary_and_returns_none():
    index = PointKDTree(SITES)
    assert index.get_any_point_in_radius([1, 0, 0], 0.) in (0, 3)
    assert index.get_any_point_in_radius([3, 0, 0], 2.) in (0, 3)
    assert index.get_any_point_in_box([1, 0, 0], [1, 0, 0]) in (0, 3)
    assert index.get_any_point_in_radius([9, 0, 0], 0.) is None
    assert index.get_any_point_in_box([9, 0, 0], [10, 1, 1]) is None
    empty = PointKDTree(np.empty((0, 3)))
    assert empty.get_any_point_in_radius([0, 0, 0], 1.) is None
    assert empty.get_any_point_in_box([0, 0, 0], [1, 1, 1]) is None


def test_fuzzy_ball_and_box_respect_required_inner_and_outer_bounds():
    points = np.array([[0., 0., 0.], [.51, 0., 0.], [.85, 0., 0.],
                       [1.15, 0., 0.], [1.5, 0., 0.], [2., 0., 0.]])
    index = PointKDTree(points)
    for rows in (index.get_points_in_radius([0, 0, 0], 1., epsilon=.2),
                 index.get_points_in_box([-1, -1, -1], [1, 1, 1], epsilon=.2)):
        assert {0, 1}.issubset(rows)
        assert set(rows).issubset({0, 1, 2, 3})
    assert index.get_any_point_in_radius([0, 0, 0], 1., epsilon=.2) in {0, 1, 2, 3}
    assert index.get_any_point_in_box([-1, -1, -1], [1, 1, 1], epsilon=.2) in {0, 1, 2, 3}


@pytest.mark.parametrize("epsilon", [-1., np.inf, np.nan])
def test_search_rejects_unusable_epsilon(epsilon):
    index = PointKDTree(SITES)
    with pytest.raises(ValueError, match="epsilon"):
        index.get_neighbors([[0, 0, 0]], 2, epsilon=epsilon)
    with pytest.raises(ValueError, match="epsilon"):
        index.get_any_point_in_box([-1, -1, -1], [1, 1, 1], epsilon=epsilon)
