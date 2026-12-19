import numpy as np
import pytest

from sindre_cgal.interpolation import get_polygon_barycentric_coordinates


SQUARE = np.array([[2., 0.], [2., 2.], [0., 2.], [0., 0.]])
CONCAVE = np.array([[0., 0.], [2., 0.], [2., 2.], [1., 1.], [0., 2.]])
METHODS = ["mean_value", "wachspress", "discrete_harmonic"]


@pytest.mark.parametrize("method", METHODS)
def test_polygon_weights_precision_boundary_and_orientation(method):
    q = np.array([[1., 1.], [1.25, .5], [2., .5], [2., 2.], [4., 1.]])
    w = get_polygon_barycentric_coordinates(SQUARE, q, method=method)
    np.testing.assert_allclose(w[:4] @ SQUARE, q[:4], atol=1e-12)
    np.testing.assert_allclose(w[:4].sum(axis=1), 1.0, atol=1e-12)
    np.testing.assert_allclose(w[0], [.25] * 4)
    np.testing.assert_allclose(w[2], [.75, .25, 0., 0.])
    np.testing.assert_array_equal(w[3], [0., 1., 0., 0.])
    assert np.isnan(w[4]).all()
    wr = get_polygon_barycentric_coordinates(SQUARE[::-1], q, method=method)
    np.testing.assert_allclose(wr[:, ::-1], w, atol=1e-12)


def test_concave_mean_value_does_not_fill_the_notch():
    q = np.array([[.3, .5], [1.5, .7], [1., 1.5]])
    w = get_polygon_barycentric_coordinates(CONCAVE, q)
    np.testing.assert_allclose(w[:2] @ CONCAVE, q[:2], atol=1e-12)
    np.testing.assert_allclose(w[:2].sum(axis=1), 1., atol=1e-12)
    assert np.isnan(w[2]).all()


@pytest.mark.parametrize("method", METHODS[1:])
def test_strict_convexity_guard(method):
    with pytest.raises(ValueError, match="strictly convex"):
        get_polygon_barycentric_coordinates(CONCAVE, [[1., .5]], method=method)


@pytest.mark.parametrize("polygon", [
    SQUARE[[0, 2, 1, 3]],
    np.vstack([SQUARE, SQUARE[0]]),
    np.array([[0, 0], [1, 0], [2, 0]]),
])
def test_reject_invalid_ring(polygon):
    with pytest.raises(ValueError, match="simple polygon|nonzero area"):
        get_polygon_barycentric_coordinates(polygon, [[1., 0.]])


def test_empty_queries_and_invalid_parameters():
    assert get_polygon_barycentric_coordinates(SQUARE, np.empty((0, 2))).shape == (0, 4)
    with pytest.raises(ValueError, match="Unknown"):
        get_polygon_barycentric_coordinates(SQUARE, [[1., 1.]], method="unknown")
    with pytest.raises(ValueError, match="finite"):
        get_polygon_barycentric_coordinates(SQUARE, [[np.nan, 1.]])


def test_mean_value_with_collinear_boundary_vertex():
    ring = np.array([[0., 0.], [1., 0.], [2., 0.], [2., 2.], [0., 2.]])
    q = np.array([[.2, 0.], [1., 0.], [1.2, .25]])
    w = get_polygon_barycentric_coordinates(ring, q)
    np.testing.assert_allclose(w @ ring, q, atol=1e-12)
    np.testing.assert_allclose(w[0], [.8, .2, 0., 0., 0.], atol=1e-12)
    np.testing.assert_array_equal(w[1], [0., 1., 0., 0., 0.])


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("reverse", [False, True])
def test_checked_fast_policy_preserves_contract(method, reverse):
    ring = np.array([[0., 0.], [4., 0.], [5., 1.], [4., 3.], [0., 2.]])
    if reverse:
        ring = ring[::-1]
    q = np.array([[1., 1.], [2., 1.5], [2., 0.], [4., 0.], [6., 2.]])
    fast = get_polygon_barycentric_coordinates(ring, q, method=method, policy="fast")
    precise = get_polygon_barycentric_coordinates(ring, q, method=method, policy="precise")
    default = get_polygon_barycentric_coordinates(ring, q, method=method)
    np.testing.assert_array_equal(default, precise)
    np.testing.assert_allclose(fast[:4], precise[:4], atol=1e-12)
    np.testing.assert_allclose(fast[:4] @ ring, q[:4], atol=1e-12)
    assert np.isnan(fast[-1]).all()


def test_checked_fast_concave_and_policy_validation():
    q = [[.3, .5], [1.5, .7], [1., 1.5]]
    a = get_polygon_barycentric_coordinates(CONCAVE, q, policy="fast")
    np.testing.assert_allclose(a[:2] @ CONCAVE, q[:2], atol=1e-12)
    assert np.isnan(a[2]).all()
    with pytest.raises(ValueError, match="Unknown polygon coordinate policy"):
        get_polygon_barycentric_coordinates(CONCAVE, q, policy="unchecked")


def test_unchecked_policies_raw_weights_and_explicit_extrapolation():
    from sindre_cgal.interpolation import get_polygon_barycentric_weights

    p = np.array([[0, 0], [2, 0], [2, 2], [0, 2]])
    q = [[.3, 1.3], [1., 1.]]
    exact = get_polygon_barycentric_coordinates(p, q)
    for policy in ("fast_unchecked", "precise_unchecked"):
        r = get_polygon_barycentric_coordinates(p, q, policy=policy)
        np.testing.assert_allclose(r, exact, atol=1e-12)
        with pytest.raises(ValueError, match="non-boundary"):
            get_polygon_barycentric_coordinates(p, [[1, 0]], policy=policy)
    r = get_polygon_barycentric_weights(p, q)
    np.testing.assert_allclose(r / r.sum(axis=1, keepdims=True), exact)
    outside = [[-0.5, 1.0]]
    o = get_polygon_barycentric_coordinates(p, outside, extrapolate=True)
    assert np.any(o < 0)
    np.testing.assert_allclose(o @ p, outside, atol=1e-9)


def test_2d_simplex_and_independent_boundary_coordinates():
    from sindre_cgal.interpolation import (
        get_polygon_boundary_coordinates,
        get_segment_barycentric_coordinates,
        get_triangle_barycentric_coordinates,
    )

    np.testing.assert_allclose(get_segment_barycentric_coordinates([[0, 0], [2, 0]], [[1, 0], [3, 0]]),
                               [[.5, .5], [-.5, 1.5]])
    with pytest.raises(ValueError, match="supporting line"):
        get_segment_barycentric_coordinates([[0, 0], [2, 0]], [[1, 1]])
    t = np.array([[0., 0], [1, 0], [0, 1]])
    q = [[0.25, 0.25], [0.5, 0], [-1., 1.]]
    np.testing.assert_allclose(get_triangle_barycentric_coordinates(t, q) @ t, q)
    valid, weights = get_polygon_boundary_coordinates(t[::-1], q)
    assert valid.tolist() == [False, True, False]
    np.testing.assert_allclose(weights[1], [0, .5, .5])
    assert np.isnan(weights[~valid]).all()
