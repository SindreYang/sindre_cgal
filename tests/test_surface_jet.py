import numpy as np
import pytest

from sindre_cgal.surface_differentials import fit_surface_jet


def patch():
    x, y = np.meshgrid(np.linspace(-.1, .1, 9), np.linspace(-.12, .12, 11))
    points = np.c_[x.ravel(), y.ravel(), (2*x*x + y*y).ravel()]
    return np.vstack(([0, 0, 0], points[np.any(points != 0, axis=1)]))


@pytest.mark.parametrize("scale,sign", [(1, 1), (2, -1), (1e-5, 1)])
def test_paraboloid_curvature_orientation_translation(scale, sign):
    # 绕 Y 轴转直角测试全局方向，不只在 XY 平面拟合。
    rot = np.array([[0, 0, 1.], [0, 1, 0], [-1, 0, 0]])
    center = np.array([1., 2, 3])
    points = (patch() @ rot.T) * scale + center
    origin, frame, coeff, condition = fit_surface_jet(points, [sign, 0, 0])
    np.testing.assert_allclose(origin, center, atol=1e-10)
    np.testing.assert_allclose(frame @ frame.T, np.eye(3), atol=1e-10)
    assert np.linalg.det(frame) == pytest.approx(1)
    np.testing.assert_allclose(frame[2], [sign, 0, 0], atol=1e-9)
    np.testing.assert_allclose(coeff * scale, [4, 2] if sign > 0 else [-2, -4], rtol=1e-7)
    assert 1 <= condition < 20


def test_monge_fourth_order_and_flat():
    points = patch()
    points[:, 2] = 0
    _, _, coefficients, _ = fit_surface_jet(points, [0, 0, 1], degree=4, order=4)
    assert len(coefficients) == 11
    np.testing.assert_allclose(coefficients, 0, atol=1e-12)


@pytest.mark.parametrize("points,normal,options", [
    (np.zeros((8, 3)), [0, 0, 1], {}),
    (np.c_[np.arange(8), np.zeros((8, 2))], [0, 0, 1], {}),
    (patch()[:4], [0, 0, 1], {}),
    (patch(), [0, 0, 0], {}),
    (patch(), [1, 0, 0], {}),
    (patch(), [0, 0, 1], {"degree": 2, "order": 3}),
])
def test_invalid_jet(points, normal, options):
    with pytest.raises(ValueError):
        fit_surface_jet(points, normal, **options)
