"""原生邻域扩展的功率、C1、梯度、排除站点测试。"""
import numpy as np
import pytest

from sindre_cgal.interpolation import (
    NaturalNeighborInterpolator2D,
    RegularNeighborInterpolator2D,
    fit_sibson_gradient_2d,
)


PTS = np.array([[0., 0], [2, 0], [2, 2], [0, 2], [1, 1]])
VALUES = 2 * PTS[:, 0] - 3 * PTS[:, 1] + 4


@pytest.mark.parametrize("method", ["sibson_c1", "sibson_c1_square", "farin_c1"])
def test_native_c1_reproduces_affine_values(method):
    index = NaturalNeighborInterpolator2D(PTS)
    q = np.array([[.7, .9], [1.4, .8], [1., 1.], [6, 6]])
    slopes = np.tile([2., -3.], (len(PTS), 1))
    actual = index.interpolate(q, VALUES, method=method, gradients=slopes)
    np.testing.assert_allclose(actual[:3], 2 * q[:3, 0] - 3 * q[:3, 1] + 4, atol=1e-11)
    assert np.isnan(actual[-1])
    if method == "farin_c1":
        assert np.isnan(index.interpolate([[1.0, 0]], VALUES, method=method, gradients=slopes)[0])


def test_native_exclusion_and_unweighted_gradient():
    index = NaturalNeighborInterpolator2D(PTS)
    o, i, w = index.get_leave_site_weights([4, 0])
    assert o.tolist() == [0, 4, 4] and i.tolist() == [0, 1, 2, 3]
    np.testing.assert_allclose(w, [.25]*4)
    g = index.fit_gradients(VALUES)
    assert np.isnan(g[:4]).all()
    np.testing.assert_allclose(g[4], [2., -3.], atol=1e-12)


def test_weighted_neighbors_exclusion_and_gradient():
    site_weights = [0, 0, 0, 0, .2]
    index = RegularNeighborInterpolator2D(PTS, site_weights)
    o, i, w = index.get_weights([[1, 1], [.7, .8]], query_weights=[.2, 0])
    assert i[:o[1]].tolist() == [4]
    np.testing.assert_allclose(w[:o[1]], [1.])
    assert o[2] > o[1]
    np.testing.assert_allclose(w[o[1]:].sum(), 1)
    offsets, ids, _ = index.get_leave_site_weights([4, 0])
    assert offsets.tolist() == [0, 4, 4] and ids.tolist() == [0, 1, 2, 3]
    np.testing.assert_allclose(index.fit_gradients(VALUES)[4], [2., -3.], atol=1e-10)


def test_explicit_sibson_gradient_with_non_normalized_weights():
    np.testing.assert_allclose(fit_sibson_gradient_2d([1., 1.], VALUES[-1], PTS[:4],
                                                       [2., 1., 3., 4.], VALUES[:4]), [2., -3.])
    with pytest.raises(ValueError, match="span"):
        fit_sibson_gradient_2d([0., 0.], 0, [[1., 0], [2., 0]], [1., 1.], [1., 2.])
