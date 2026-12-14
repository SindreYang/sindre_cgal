import numpy as np
import pytest

from sindre_cgal.interpolation import NaturalNeighborInterpolator2D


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


def quadratic_samples(xy):
    x, y = np.asarray(xy).T
    return 3 + 2*x - y + 4*x*x + 3*x*y - 2*y*y


def quadratic_gradients(xy):
    x, y = np.asarray(xy).T
    return np.column_stack([2 + 8*x + 3*y, -1 + 3*x - 4*y])


def test_quadratic_reproduces_polynomial_on_nonuniform_sites_and_boundary():
    sites = np.vstack([SITES, [[.35, .51], [.62, .73], [.12, .26]]])[::-1]
    interp = NaturalNeighborInterpolator2D(sites)
    queries = [[.23, .73], [.55, .35], [0, .25], [.35, .51], [1, 1], [1.1, .2]]
    values = quadratic_samples(sites)
    gradients = quadratic_gradients(sites)
    out = interp.interpolate(queries, values, method="quadratic", gradients=gradients)
    np.testing.assert_allclose(out[:-1], quadratic_samples(queries[:-1]), rtol=0, atol=2e-14)
    assert np.isnan(out[-1])
    assert not np.allclose(interp.interpolate(queries[:2], values), out[:2])


def test_quadratic_empty_batch_and_default_multichannel_unchanged():
    interp = NaturalNeighborInterpolator2D(SITES)
    values = quadratic_samples(SITES)
    gradients = quadratic_gradients(SITES)
    kw = {"method": "quadratic", "gradients": gradients}
    assert interp.interpolate(np.empty((0, 2)), values, **kw).shape == (0,)
    assert np.isnan(interp.interpolate([[2, 2], [0, -1]], values, **kw)).all()
    channels = np.column_stack([values, -values])
    queries = [[.5, .5], [0, .25]]
    np.testing.assert_array_equal(
        interp.interpolate(queries, channels), interp.interpolate(queries, channels, method="linear")
    )
    with pytest.raises(ValueError, match="finite"):
        interp.interpolate([[np.inf, .5]], values, **kw)


@pytest.mark.parametrize("values,options,error", [
    (np.ones((4, 2)), {"method": "quadratic", "gradients": np.zeros((4, 2))}, "scalar site"),
    (np.ones(3), {"method": "quadratic", "gradients": np.zeros((4, 2))}, "scalar site"),
    ([1, 2, 3, np.nan], {"method": "quadratic", "gradients": np.zeros((4, 2))}, "scalar site"),
    (np.ones(4), {"method": "quadratic"}, "site gradients"),
    (np.ones(4), {"method": "quadratic", "gradients": np.zeros((4, 3))}, "site gradients"),
    (np.ones(4), {"method": "quadratic", "gradients": np.zeros((3, 2))}, "site gradients"),
    (np.ones(4), {"method": "quadratic", "gradients": np.full((4, 2), np.inf)}, "site gradients"),
    (np.ones(4), {"gradients": np.zeros((4, 2))}, "only supported"),
    (np.ones(4), {"method": "unknown"}, "Expected method"),
])
def test_interpolate_rejects_incompatible_quadratic_inputs(values, options, error):
    with pytest.raises(ValueError, match=error):
        NaturalNeighborInterpolator2D(SITES).interpolate([[.5, .5]], values, **options)


def test_quadratic_matches_independent_cgal_6_2_1_reference():
    sites = np.array([[0., 0.], [4., 0.], [4., 3.], [0., 3.], [1., 1.], [3., 2.]])
    x, y = sites.T
    values = 1 + 2*x - 3*y + 3*x*x + 2*x*y + 4*y*y
    gradients = np.column_stack([2 + 6*x + 2*y, -3 + 2*x + 8*y])
    queries = [[1.25, .75], [2, 1.5], [2, 0], [1, 1], [6, 1]]
    interp = NaturalNeighborInterpolator2D(sites)
    result = interp.interpolate(queries, values, method="quadratic", gradients=gradients)
    # 原生 CGAL 6.2.1 单独执行得到的精确二进制有效结果。
    np.testing.assert_array_equal(result, [10.0625, 27.5, 17., 9., np.nan])
