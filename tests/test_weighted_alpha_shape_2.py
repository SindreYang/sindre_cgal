import numpy as np
import pytest

from sindre_cgal.alpha_shape import AlphaShape2D


TRI = np.array([[0., 0.], [2., 0.], [0., 2.]])


@pytest.mark.parametrize("alpha", [0., 1., 2.])
def test_zero_weights_match_unweighted(alpha):
    weighted = AlphaShape2D(TRI, weights=[0., 0., 0.])
    basic = AlphaShape2D(TRI)
    for a, b in zip(weighted.get_shape(alpha, regularized=False), basic.get_shape(alpha, regularized=False)):
        if a.ndim == 2:
            assert {tuple(sorted(row)) for row in a} == {tuple(sorted(row)) for row in b}
        else:
            np.testing.assert_array_equal(a, b)
    assert not len(weighted.get_hidden_vertices()) and not len(basic.get_hidden_vertices())


def test_equal_weights_shift_events_and_exact_radius_boundary():
    shape = AlphaShape2D(TRI, weights=[1., 1., 1.])
    f, b, s, v = shape.get_shape(0., regularized=False)
    assert len(f) == len(b) == len(v) == 0
    np.testing.assert_array_equal(s, [[0, 1], [0, 2]])
    f, b, s, v = shape.get_shape(1.)
    np.testing.assert_array_equal(np.sort(f), [[0, 1, 2]])
    np.testing.assert_array_equal(b, [[0, 1], [0, 2], [1, 2]])
    assert not len(s) and not len(v)
    assert any(np.isclose(shape.get_critical_alphas(), 1.))


def test_weight_normalization_prevents_collision_with_cgal_sentinel():
    sites = [[0., 0.], [2., 0.], [2., 2.], [0., 2.]]
    # 两个三角面的精确幂临界值为 2 - 3 = -1，与原生无穷哨兵值相同。
    shape = AlphaShape2D(sites, weights=[3.] * 4)
    f, b, s, _ = shape.get_shape(0., regularized=False)
    assert f.shape == (2, 3)
    assert len(b) == 4 and len(s) == 0
    np.testing.assert_array_equal(b, [[0, 1], [0, 3], [1, 2], [2, 3]])


def test_hidden_site_retains_original_indices_without_becoming_isolated():
    points = np.vstack([TRI[:1], [.5, .5], TRI[1:]])
    shape = AlphaShape2D(points, weights=[0., -10., 0., 0.])
    np.testing.assert_array_equal(shape.get_hidden_vertices(), [1])
    np.testing.assert_array_equal(shape.get_shape(0., regularized=False)[3], [0, 2, 3])
    np.testing.assert_array_equal(np.sort(shape.get_shape(4.)[0]), [[0, 2, 3]])


@pytest.mark.parametrize("weights", [[0, 1], [[0], [0], [0]], [0., 0., np.nan]])
def test_rejects_invalid_weights(weights):
    with pytest.raises(ValueError, match="weight"):
        AlphaShape2D(TRI, weights=weights)


def test_rejects_negative_alpha_and_duplicate_coordinates():
    with pytest.raises(ValueError, match="Alpha"):
        AlphaShape2D(TRI, weights=[0, 1, 0]).get_shape(-1.)
    with pytest.raises(ValueError, match="Duplicate"):
        AlphaShape2D(np.vstack([TRI, TRI[0]]), weights=[0, 1, 0, 10])
