"""验证自适应降采样的属性行号，以及 WLOP 的样本数和真实坐标变化。"""
import numpy as np
import pytest

from sindre_cgal.reconstruction import get_pointset_hierarchy_indices
from sindre_cgal.reconstruction import pointset_wlop_regularization


def plane():
    x, y = np.meshgrid(np.arange(10.0), np.arange(8.0))
    z = 0.14 * (-1.0) ** (x + y)
    return np.column_stack((x.ravel(), y.ravel(), z.ravel()))


def test_hierarchy_retains_centroid_nearest_source_rows():
    p = np.column_stack(([0, 1, 2, 8, 9, 10], np.zeros(6), np.zeros(6))).astype(np.float64)
    before = p.copy()
    ids = get_pointset_hierarchy_indices(p, cluster_size=3)
    np.testing.assert_array_equal(ids, [1, 4])
    assert ids.dtype == np.int32
    np.testing.assert_array_equal(p, before)
    np.testing.assert_array_equal((np.arange(6) * 2)[ids], [2, 8])


def test_variation_can_subdivide_a_cluster_below_the_count_limit():
    points = np.vstack((-np.eye(3), np.eye(3)))
    assert len(get_pointset_hierarchy_indices(points, cluster_size=12)) == 1
    assert len(get_pointset_hierarchy_indices(points, cluster_size=12, maximum_variation=0.05)) > 1


def test_hierarchy_unit_clusters_keep_all_rows():
    points = plane()
    np.testing.assert_array_equal(get_pointset_hierarchy_indices(points, cluster_size=1), np.arange(len(points)))


def test_hierarchy_accepts_one_point_and_degenerate_repeated_coordinates():
    np.testing.assert_array_equal(get_pointset_hierarchy_indices([[1, 2, 3]]), [0])
    points = np.array([[1, 2, 3]] * 8)
    ids = get_pointset_hierarchy_indices(points, cluster_size=1)
    assert len(ids) == 1 and 0 <= ids[0] < len(points)


@pytest.mark.parametrize("uniform", [False, True])
def test_wlop_resamples_and_denoises_a_known_plane(uniform):
    p = plane()
    before = p.copy()
    q = pointset_wlop_regularization(p, retain_percentage=50, neighbor_radius=2.8,
                                     iterations=8, require_uniform_sampling=uniform)
    assert q.shape == (40, 3) and q.dtype == np.float64
    assert np.isfinite(q).all()
    assert np.sqrt(np.mean(q[:, 2] ** 2)) < 0.065
    np.testing.assert_array_equal(p, before)


def test_wlop_uses_auto_radius_and_floors_count():
    q = pointset_wlop_regularization(plane(), retain_percentage=33.3, iterations=2)
    assert q.shape == (26, 3) and np.isfinite(q).all()


@pytest.mark.parametrize("points", [np.empty((0, 3)), np.zeros((5, 2)), [[1, 2, np.inf]], [[1e260, 2, 3]]])
def test_hierarchy_rejects_unsafe_arrays(points):
    with pytest.raises(ValueError):
        get_pointset_hierarchy_indices(points)


@pytest.mark.parametrize("kwargs", [
    {"cluster_size": 0}, {"cluster_size": True}, {"cluster_size": 1.5},
    {"cluster_size": 2**31}, {"maximum_variation": np.nan}, {"maximum_variation": 0.5},
])
def test_hierarchy_rejects_invalid_controls(kwargs):
    with pytest.raises((TypeError, ValueError)):
        get_pointset_hierarchy_indices(plane(), **kwargs)


@pytest.mark.parametrize("points", [np.empty((0, 3)), np.zeros((8, 3)), [[1, 0, 0], [2, 0, 0]]])
def test_wlop_rejects_short_or_duplicate_points(points):
    with pytest.raises(ValueError):
        pointset_wlop_regularization(points)


@pytest.mark.parametrize("kwargs", [
    {"retain_percentage": 0}, {"retain_percentage": 0.5}, {"retain_percentage": 101},
    {"retain_percentage": np.nan}, {"neighbor_radius": 0}, {"neighbor_radius": np.inf},
    {"neighbor_radius": 1e-250}, {"iterations": 0}, {"iterations": 0.5},
    {"require_uniform_sampling": "yes"},
])
def test_wlop_rejects_invalid_controls(kwargs):
    with pytest.raises((TypeError, ValueError)):
        pointset_wlop_regularization(plane(), **kwargs)
