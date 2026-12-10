import numpy as np
import pytest

from compas_cgal.spatial_sorting import get_spatial_sort_order


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("method", ["hilbert", "multiscale"])
@pytest.mark.parametrize("pivot", ["median", "middle"])
def test_full_permutation_and_neighborhood_locality(dim, method, pivot):
    rng = np.random.default_rng(6)
    points = rng.uniform(-1, 1, size=(512, dim))
    before = points.copy()
    ids = get_spatial_sort_order(points, method=method, pivot=pivot)
    np.testing.assert_array_equal(np.sort(ids), np.arange(len(points)))
    np.testing.assert_array_equal(points, before)
    assert np.linalg.norm(np.diff(points[ids], axis=0), axis=1).mean() < .4


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("pivot", ["median", "middle"])
def test_duplicate_points_and_flat_axes(dim, pivot):
    points = np.zeros((256, dim))
    points[:, -1] = np.arange(256) % 17
    for group in [points, np.zeros_like(points), points[:1], points[:0]]:
        ids = get_spatial_sort_order(group, pivot=pivot)
        np.testing.assert_array_equal(np.sort(ids), np.arange(len(group)))
        assert ids.dtype == np.int32


@pytest.mark.parametrize("points,kw", [
    ([[0, 0, 0, 0]], {}),
    ([0, 0], {}),
    ([[np.nan, 1]], {}),
    ([[np.inf, 1]], {}),
    ([[0, 1],[1, 2]], {"method": "zorder"}),
    ([[0, 1],[1, 2]], {"pivot": "center"}),
    ([[1.65e308, 0],[1.7e308, 1]], {"pivot": "middle"}),
])
def test_invalid_arguments(points, kw):
    with pytest.raises(ValueError):
        get_spatial_sort_order(points, **kw)
