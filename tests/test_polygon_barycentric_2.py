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
