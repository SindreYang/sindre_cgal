import numpy as np
import pytest

from compas_cgal.interpolation import NaturalNeighborInterpolator2D


SITES = np.array([[1., 1.], [0., 0.], [0., 1.], [1., 0.]])


def test_center_site_and_hull_edge_weights():
    interp = NaturalNeighborInterpolator2D(SITES)
    offsets, indices, weights = interp.get_weights([[.5, .5], [0., 1.], [.25, 0.]])
    np.testing.assert_array_equal(offsets, [0, 4, 5, 7])
    np.testing.assert_array_equal(indices, [0, 1, 2, 3, 2, 1, 3])
    np.testing.assert_allclose(weights, [.25, .25, .25, .25, 1., .75, .25])


def test_affine_linear_precision_and_no_extrapolation():
    interp = NaturalNeighborInterpolator2D(SITES)
    Q = np.array([[2., 0.], [.3, .2], [0., -.1], [.4, .8], [1.01, 1.]])
    vals = 5 + 2 * SITES[:, 0] - 3 * SITES[:, 1]
    out = interp.interpolate(Q, vals)
    np.testing.assert_array_equal(np.isnan(out), [True, False, True, False, True])
    np.testing.assert_allclose(out[[1, 3]], 5 + 2 * Q[[1, 3], 0] - 3 * Q[[1, 3], 1])
    np.testing.assert_array_equal(interp.get_weights(Q)[0][[0, 1, 2, 3, 4, 5]], [0, 0, 4, 4, 8, 8])
    # 同一实例可用另一组值及坐标重复求值。
    channels = np.column_stack([vals, -vals])
    np.testing.assert_allclose(interp.interpolate(Q[[1, 3]], channels), np.column_stack([out[[1, 3]], -out[[1, 3]]]))


def test_empty_and_all_outside_batches():
    interp = NaturalNeighborInterpolator2D(SITES)
    offsets, ids, weights = interp.get_weights(np.empty((0, 2)))
    np.testing.assert_array_equal(offsets, [0])
    assert ids.shape == weights.shape == (0,)
    assert interp.interpolate(np.empty((0, 2)), SITES).shape == (0, 2)
    assert np.isnan(interp.interpolate([[4, 4]], SITES)).all()


@pytest.mark.parametrize("sites,msg", [
    (SITES[:2], "three"),
    (np.array([[0, 0], [1, 1], [2, 2]]), "collinear"),
    (np.vstack([SITES, SITES[0]]), "Duplicate"),
    (np.ones((4, 3)), "Nx2"),
    (np.array([[0, 0], [1, 1], [np.nan, 1]]), "finite"),
])
def test_invalid_sites(sites, msg):
    with pytest.raises(ValueError, match=msg):
        NaturalNeighborInterpolator2D(sites)


def test_invalid_query_and_values():
    interp = NaturalNeighborInterpolator2D(SITES)
    with pytest.raises(ValueError, match="finite"):
        interp.get_weights([[np.inf, 0.]])
    with pytest.raises(ValueError, match="site values"):
        interp.interpolate([[0., 0.]], [1., 2.])


def test_nonuniform_samples_reproduce_affine_channels():
    rng = np.random.default_rng(109)
    sites = np.vstack([SITES, rng.random((44, 2))])
    sites = sites[rng.permutation(len(sites))]
    queries = rng.random((100, 2))
    coeffs = np.array([[2., -3., 4.], [.5, .125, -.75]])
    base = np.array([.25, 3., -.5])
    result = NaturalNeighborInterpolator2D(sites).interpolate(queries, sites @ coeffs + base)
    np.testing.assert_allclose(result, queries @ coeffs + base, atol=2e-14, rtol=0)
