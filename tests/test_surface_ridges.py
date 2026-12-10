"""曲面脊线解析测试；不依赖拟合算法误差。"""

import numpy as np
import pytest

from sindre_cgal.surface_ridges import RidgeType
from sindre_cgal.surface_ridges import get_surface_ridges


def parabolic_cylinder():
    # z=x²/2 沿 y 方向拉伸，最大主曲率在 x=0 沿 y 方向形成椭圆脊。
    x, y = np.meshgrid(np.linspace(-0.8, 0.8, 8), np.linspace(0, 1, 6), indexing="ij")
    x, y = x.ravel(), y.ravel()
    vertices = np.column_stack((x, y, x**2 / 2))
    faces = []
    for i in range(7):
        for j in range(5):
            a = 6*i + j
            faces += [[a, a+6, a+7], [a, a+7, a+1]]
    zero = np.zeros_like(x)
    scale = np.sqrt(1 + x*x)
    curvatures = np.column_stack((1/scale**3, zero))
    derivatives = np.column_stack((-3*x/scale**6, zero))
    d1 = np.column_stack((1/scale, zero, x/scale))
    d2 = np.column_stack((zero, np.ones_like(x), zero))
    # P1=(k1-k2)*d²(k1)/ds²，因为 b1=0。
    p1 = (-3 + 18*x*x) / scale**12
    tests = np.column_stack((p1, zero))
    return (vertices, np.asarray(faces)), curvatures, derivatives, d1, d2, tests


@pytest.mark.parametrize("kind,expected", [("max", RidgeType.MAX_ELLIPTIC),
                                            ("crest", RidgeType.MAX_CREST)])
@pytest.mark.parametrize("fourth", [False, True])
def test_parabolic_cylinder_ridge(kind, expected, fourth):
    mesh, k, b, d1, d2, p = parabolic_cylinder()
    v, offsets, kinds, metrics, edges, weights = get_surface_ridges(
        mesh, k, b, d1, d2, kind=kind, ridge_tests=p if fourth else None,
    )
    np.testing.assert_array_equal(kinds, [expected])
    np.testing.assert_array_equal(offsets, [0, 11])
    np.testing.assert_allclose(v[:, 0], 0, atol=1e-15)
    np.testing.assert_allclose(np.sort(v[:, 1]), np.linspace(0, 1, 11))
    assert min(v[:, 2]) > 0  # 穿边点属于离散网格，而非精确连续曲面。
    assert metrics[0, 0] == pytest.approx(k[18, 0])
    if fourth:
        assert metrics[0, 1] != 0
    else:
        assert metrics[0, 1] == 0
    xyz = mesh[0]
    np.testing.assert_allclose(v, weights[:, None] * xyz[edges[:, 0]]
                               + (1 - weights[:, None]) * xyz[edges[:, 1]])


def test_minimum_ridge_with_reversed_normal():
    mesh, k, b, d1, d2, p = parabolic_cylinder()
    v, offsets, kinds, *_ = get_surface_ridges(
        (mesh[0], mesh[1][:, ::-1]), -k[:, ::-1], -b[:, ::-1], d2, d1,
        kind="min", ridge_tests=p[:, ::-1],
    )
    np.testing.assert_array_equal(kinds, [RidgeType.MIN_ELLIPTIC])
    np.testing.assert_array_equal(offsets, [0, 11])
    np.testing.assert_allclose(v[:, 0], 0, atol=1e-15)
    np.testing.assert_allclose(np.sort(v[:, 1]), np.linspace(0, 1, 11))


@pytest.mark.parametrize("no_faces", [False, True])
def test_empty_results(no_faces):
    mesh, k, b, d1, d2, _ = parabolic_cylinder()
    if no_faces:
        mesh = mesh[0], []
    v, offsets, kinds, metrics, edges, weights = get_surface_ridges(
        mesh, k, b, d1, d2, kind="min",
    )
    np.testing.assert_array_equal(offsets, [0])
    assert v.shape == (0, 3)
    assert metrics.shape == edges.shape == (0, 2)
    assert kinds.shape == weights.shape == (0,)


def test_mesh_without_vertices():
    a, b = np.empty((0, 3)), np.empty((0, 2))
    result = get_surface_ridges((a, []), b, b, a, a)
    assert result[0].shape == (0, 3)
    np.testing.assert_array_equal(result[1], [0])


@pytest.mark.parametrize("bad", ["nan", "size", "nonunit", "notorthogonal", "reversed",
                                  "floating_indices", "out_of_range", "zeroarea",
                                  "same_face", "overflow", "orthogonal_edge"])
def test_invalid_ridge_inputs(bad):
    mesh, k, b, d1, d2, _ = parabolic_cylinder()
    if bad == "nan":
        k[0, 0] = np.nan
    if bad == "size":
        d2 = d2[1:]
    if bad == "nonunit":
        d1[0] *= 2
    if bad == "notorthogonal":
        d2[0] = d1[0]
    if bad == "reversed":
        k[0] = k[0, ::-1]
    if bad == "floating_indices":
        mesh = mesh[0], mesh[1].astype(float)
    if bad == "out_of_range":
        mesh[1][0, 0] = len(mesh[0])
    if bad == "zeroarea":
        mesh[1][0, 0] = mesh[1][0, 1]
    if bad == "same_face":
        mesh = mesh[0], np.vstack((mesh[1], mesh[1][0]))
    if bad == "overflow":
        b[0, 0] = b[1, 0] = 1e308
    if bad == "orthogonal_edge":
        face = mesh[1][0]
        d1[face] = [[1, 0, 0], [0, 1, 0], [1, 0, 0]]
        d2[face] = [0, 0, 1]
        b[face, 0] = [1, 1, -1]
    with pytest.raises(ValueError):
        get_surface_ridges(mesh, k, b, d1, d2)
