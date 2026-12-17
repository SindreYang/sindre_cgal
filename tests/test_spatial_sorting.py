import numpy as np
import pytest

from sindre_cgal.spatial_sorting import get_spatial_sort_order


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


@pytest.mark.parametrize("dimension", [1, 4, 8, 12])
@pytest.mark.parametrize("method", ["hilbert", "multiscale"])
@pytest.mark.parametrize("pivot", ["median", "middle"])
def test_high_dimensional_native_sort_preserves_original_rows(dimension, method, pivot):
    from sindre_cgal.spatial_sorting import get_spatial_sort_order_nd

    rng = np.random.default_rng(46)
    p = rng.normal(size=(128, dimension))
    p[5] = p[6]
    if dimension > 1:
        p[:, -1] = 4.
    old = p.copy()
    extra = {"multiscale_threshold": 1, "ratio": .18} if method == "multiscale" else {}
    ids = get_spatial_sort_order_nd(p, method=method, pivot=pivot, **extra)
    np.testing.assert_array_equal(np.sort(ids), np.arange(len(p)))
    np.testing.assert_array_equal(p, old)
    for empty in (p[:0], p[:1]):
        assert get_spatial_sort_order_nd(empty, method=method, pivot=pivot, **extra).tolist() == list(range(len(empty)))


@pytest.mark.parametrize("method", ["hilbert", "multiscale"])
@pytest.mark.parametrize("pivot", ["median", "middle"])
def test_sphere_uses_explicit_center_radius_and_original_rows(method, pivot):
    from sindre_cgal.spatial_sorting import get_spherical_spatial_sort_order

    rng = np.random.default_rng(366)
    unit = rng.normal(size=(132, 3))
    unit /= np.linalg.norm(unit, axis=1, keepdims=True)
    unit[0] = unit[1]
    center = np.array([8., -6., -2.])
    points = center + 4. * unit
    opts = {"multiscale_threshold": 16, "ratio": .23} if method == "multiscale" else {}
    ids = get_spherical_spatial_sort_order(points, center=center, squared_radius=16.,
                                           method=method, pivot=pivot, **opts)
    np.testing.assert_array_equal(np.sort(ids), np.arange(len(points)))
    np.testing.assert_array_equal(ids, get_spherical_spatial_sort_order(unit, method=method, pivot=pivot, **opts))
    with pytest.raises(ValueError, match="sphere"):
        get_spherical_spatial_sort_order(points * 2., center=center, squared_radius=16.,
                                         method=method, pivot=pivot, **opts)


def test_custom_thresholds_and_prefix_ratio_take_effect_without_default_change():
    points = np.random.default_rng(53).uniform(-1., 1., size=(256, 2))
    fine = get_spatial_sort_order(points, hilbert_threshold=1)
    coarse = get_spatial_sort_order(points, hilbert_threshold=32)
    assert not np.array_equal(fine, coarse)
    no_prefix = get_spatial_sort_order(points, method="multiscale", hilbert_threshold=1, multiscale_threshold=257)
    np.testing.assert_array_equal(fine, no_prefix)
    fraction1 = get_spatial_sort_order(points, method="multiscale", multiscale_threshold=8, ratio=.2)
    fraction2 = get_spatial_sort_order(points, method="multiscale", multiscale_threshold=8, ratio=.6)
    assert not np.array_equal(fraction1, fraction2)
    for out in (fine, coarse, no_prefix, fraction1, fraction2):
        np.testing.assert_array_equal(np.sort(out), np.arange(len(points)))
    with pytest.raises(ValueError, match="multiscale"):
        get_spatial_sort_order(points, ratio=.1)
    with pytest.raises(ValueError, match="recursion"):
        get_spatial_sort_order(np.tile(points, (2, 1)), method="multiscale",
                               multiscale_threshold=1, ratio=.999999)
