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
