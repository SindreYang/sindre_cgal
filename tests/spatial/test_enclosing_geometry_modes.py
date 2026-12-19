"""CGAL 6.2.1 扩展包围体：以独立解析几何和实际结果最大偏差验收。"""
import numpy as np
import pytest

from sindre_cgal import geometry_primitives as geom


def test_minimum_ellipse_of_rectangle_and_degenerate():
    center = np.array([3.0, -4.0])
    p = center + np.array([[-2, -1], [2, -1], [2, 1], [-2, 1], [0, 0]])
    found, q = geom.get_minimum_enclosing_ellipse(p)
    np.testing.assert_allclose(found, center, atol=1e-8)
    np.testing.assert_allclose(q, np.diag([1 / 8, 1 / 2]), atol=1e-8)
    with pytest.raises(ValueError, match="degenerate"):
        geom.get_minimum_enclosing_ellipse([[0, 0], [1, 0], [2, 0]])


def test_minimum_parallelogram_and_strip_analytic():
    base = np.array([[0, 0], [6, 0], [7, 1], [1, 1]])
    p = np.vstack([base, [[3, .5], [2, .5]]])
    corners = geom.get_minimum_enclosing_parallelogram(p)
    area = .5 * abs(corners[:, 0] @ np.roll(corners[:, 1], 1) - corners[:, 1] @ np.roll(corners[:, 0], 1))
    assert area == pytest.approx(6.)
    np.testing.assert_allclose(corners[0] + corners[2], corners[1] + corners[3])
    lines, width = geom.get_minimum_enclosing_strip(p)
    assert width == pytest.approx(1.)
    np.testing.assert_allclose(np.linalg.norm(lines[:, :2], axis=1), 1.)
    assert np.allclose(np.min(abs(p @ lines[:, :2].T + lines[:, 2]), axis=0), 0.)


@pytest.mark.parametrize("p", [2, 3, 4])
def test_rectangular_centers_native_p_contract(p):
    rows = np.array([[k * 12 + dx, y] for k in range(p) for dx in (0, 2) for y in (-1, 1)], dtype=float)
    c, r = geom.get_rectangular_p_centers(rows, p)
    assert c.shape == (p, 2)
    assert r == pytest.approx(1)
    assert np.max(np.min(np.max(abs(rows[:, None, :] - c[None, :, :]), axis=-1), axis=1)) == pytest.approx(r)
    with pytest.raises(ValueError):
        geom.get_rectangular_p_centers(rows, p=5)


def test_nd_ellipse_full_dimension_and_enclosing():
    center = [2., -3., 4., 5.]
    radius = np.array([1., 2., 2., 3.])
    axes = np.diag(radius)
    p = center + np.vstack([axes, -axes])
    c, q, achieved = geom.get_approximate_nd_ellipsoid(p, epsilon=.08)
    np.testing.assert_allclose(c, center, atol=.08)
    assert np.linalg.eigvalsh(q).min() > 0
    assert np.max(np.einsum("ni,ij,nj->n", p-c, q, p-c)) <= 1 + 1e-10
    assert 0 <= achieved < .5
    with pytest.raises(ValueError):
        geom.get_approximate_nd_ellipsoid(np.ones((5, 4)))


def test_exact_nd_sphere_five_dimensional_and_annulus_four_dimensional():
    directions = np.eye(5)
    p = np.vstack((3 * directions, -3 * directions, np.zeros((1, 5))))
    c, r, support = geom.get_exact_nd_enclosing_sphere(p)
    np.testing.assert_allclose(c, 0, atol=1e-12)
    assert r == pytest.approx(3.)
    assert len(support) and np.all(np.linalg.norm(p[support], axis=1) == 3)
    arms = np.vstack([np.eye(4), -np.eye(4)])
    c, inner, outer = geom.get_exact_nd_enclosing_annulus(np.vstack([arms, 2 * arms]))
    np.testing.assert_allclose(c, 0, atol=1e-12)
    assert inner == pytest.approx(1.)
    assert outer == pytest.approx(2.)


@pytest.mark.parametrize("exact", [False, True])
def test_minimum_ball_of_balls_two_active_spheres_and_interior(exact):
    p = np.array([[-3, 0, 0], [3, 0, 0], [0, 0, 0]])
    sizes = np.array([1., 3., 1.])
    c, r, supports = geom.get_minimum_enclosing_ball_of_balls(p, sizes, exact=exact)
    np.testing.assert_allclose(c, [1, 0, 0], atol=1e-12)
    assert r == pytest.approx(5)
    assert set(supports) == {0, 1}
    with pytest.raises(ValueError, match="nonnegative"):
        geom.get_minimum_enclosing_ball_of_balls(p, [1, -3, 1], exact=exact)


@pytest.mark.parametrize("dimension", [2, 3])
def test_native_support_from_original_points_and_no_interior(dimension):
    source = np.array([[-4, 0, 0], [4, 0, 0], [0, 1, 0], [4, 0, 0]])[:, :dimension]
    c, r, support = geom.get_minimum_enclosing_ball_with_support(source)
    np.testing.assert_allclose(c, 0, atol=1e-12)
    assert r == pytest.approx(4)
    assert set(support) == {0, 1}
    legacy = geom.get_min_enclosing_ball(source)
    np.testing.assert_allclose(legacy[0], c, atol=1e-12)
    assert legacy[1] == pytest.approx(r)
