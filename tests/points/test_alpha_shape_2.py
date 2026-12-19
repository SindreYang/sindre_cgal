import numpy as np
import pytest

from sindre_cgal.alpha_shape import AlphaShape2D


POINTS = np.array([[0., 0.], [2., 0.], [0., 2.], [10., 11.]])


def test_general_mode_keeps_singular_edges_and_isolated_vertices():
    shape = AlphaShape2D(POINTS)
    faces, boundary, singular, isolated = shape.get_shape(1.0, regularized=False)
    assert faces.shape == (0, 3) and boundary.shape == (0, 2)
    np.testing.assert_array_equal(singular, [[0, 1], [0, 2]])
    np.testing.assert_array_equal(isolated, [3])


def test_alpha_zero_and_repeated_queries_in_both_modes():
    shape = AlphaShape2D(POINTS)
    f, e, s, v = shape.get_shape(0, regularized=False)
    assert not len(f) and not len(e) and not len(s)
    np.testing.assert_array_equal(v, np.arange(len(POINTS)))
    assert all(not len(x) for x in shape.get_shape(1.0))

    for mode in [False, True, False]:
        f, e, s, v = shape.get_shape(2.0, regularized=mode)
        np.testing.assert_array_equal(np.sort(f, axis=1), [[0, 1, 2]])
        np.testing.assert_array_equal(e, [[0, 1], [0, 2], [1, 2]])
        assert len(s) == 0
        np.testing.assert_array_equal(v, [] if mode else [3])
        assert f.dtype == e.dtype == s.dtype == v.dtype == np.int32


def test_critical_values_and_large_alpha_reach_convex_hull():
    shape = AlphaShape2D([[0., 1.], [0., 0.], [1., 0.], [1., 1.], [.5, .5]])
    critical = shape.get_critical_alphas()
    assert critical.ndim == 1 and len(critical) > 0
    assert np.all(np.isfinite(critical)) and np.all(np.diff(critical) >= 0)
    assert any(np.isclose(critical, .25))
    f, b, s, v = shape.get_shape(10.0, regularized=False)
    assert f.shape == (4, 3) and len(s) == len(v) == 0
    np.testing.assert_array_equal(b, [[0, 1], [0, 3], [1, 2], [2, 3]])
    assert np.all(np.any(f == 4, axis=1))


@pytest.mark.parametrize("alpha", [-1., np.inf, np.nan])
def test_invalid_alpha(alpha):
    with pytest.raises(ValueError, match="Alpha"):
        AlphaShape2D(POINTS).get_shape(alpha)


@pytest.mark.parametrize("points,msg", [
    (POINTS[:2], "at least three"),
    (np.vstack([POINTS, POINTS[0]]), "Duplicate"),
    ([[0., 0.], [1., 1.], [2., 2.]], "collinear"),
    ([[0, 0], [1, 1], [np.nan, 0]], "finite"),
])
def test_invalid_points(points, msg):
    with pytest.raises(ValueError, match=msg):
        AlphaShape2D(points)


def test_regularized_result_does_not_bridge_separated_components():
    triangle = np.array([[0., 0.], [2., 0.], [0., 2.]])
    sites = np.vstack([triangle, triangle + [10., 0.]])[[0, 3, 1, 4, 2, 5]]
    faces, edges, singular, isolated = AlphaShape2D(sites).get_shape(2.)
    assert {tuple(sorted(face)) for face in faces} == {(0, 2, 4), (1, 3, 5)}
    assert len(edges) == 6 and not len(singular) and not len(isolated)
