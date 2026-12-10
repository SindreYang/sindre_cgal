"""对比 Jet 曲面法线与 VCM 几何法线，并验证旧 PCA 默认行为。"""
import numpy as np
import pytest

from compas_cgal.reconstruction import pointset_normal_estimation


def parabola():
    u, v = np.meshgrid(np.linspace(-1, 1, 11), np.linspace(-0.75, 0.75, 11))
    x, y = u.ravel(), v.ravel()
    return np.column_stack((x, y, 0.2 * x**2 + 0.17 * y**2))


def sphere():
    i = np.arange(144, dtype=float) + 0.5
    z = 1 - 2 * i / len(i)
    r = np.sqrt(1 - z*z)
    theta = i * np.pi * (3 - np.sqrt(5))
    return np.column_stack((r * np.cos(theta), r * np.sin(theta), z))


def test_jet_fits_curved_surface_and_keeps_point_normal_pairing():
    xyz = parabola()
    before = xyz.copy()
    p, n = pointset_normal_estimation(xyz, neighbors=12, method="jet")
    np.testing.assert_array_equal(xyz, before)
    assert {tuple(row) for row in p} == {tuple(row) for row in xyz}
    exact = np.column_stack((-0.4 * p[:, 0], -0.34 * p[:, 1], np.ones(len(p))))
    exact /= np.linalg.norm(exact, axis=1)[:, None]
    np.testing.assert_allclose(np.linalg.norm(n, axis=1), 1)
    cos = np.abs(np.einsum("ij,ij->i", n, exact))
    assert np.quantile(cos, 0.05) > 0.99


def test_jet_supports_planar_points_with_small_neighbor_limit():
    xyz = parabola()
    xyz[:, 2] = 0
    p, n = pointset_normal_estimation(xyz, neighbors=5, method="jet", erase=True)
    assert len(p) == len(xyz)
    np.testing.assert_allclose(np.abs(n[:, 2]), 1)


@pytest.mark.parametrize("convolution", [0, 0.28])
def test_vcm_unit_sphere_normals_align_with_the_radial_direction(convolution):
    xyz = sphere()
    p, n = pointset_normal_estimation(xyz, method="vcm", offset_radius=0.28, convolution_radius=convolution)
    assert p.shape == n.shape == xyz.shape
    assert {tuple(row) for row in p} == {tuple(row) for row in xyz}
    np.testing.assert_allclose(np.linalg.norm(n, axis=1), 1)
    cos = np.abs(np.einsum("ij,ij->i", p, n))
    assert np.quantile(cos, 0.05) > 0.92


def test_explicit_pca_uses_original_algorithm():
    xyz = parabola()
    p, n = pointset_normal_estimation(xyz)
    q, m = pointset_normal_estimation(xyz, method="pca")
    np.testing.assert_array_equal(q, p)
    np.testing.assert_allclose(m, n)


@pytest.mark.parametrize("kwargs", [
    {"method": "absent"}, {"method": "pca", "offset_radius": 1},
    {"method": "jet", "convolution_radius": 0}, {"method": "jet", "neighbors": 4},
    {"method": "jet", "neighbors": 6.5}, {"method": "vcm"},
    {"method": "vcm", "offset_radius": 0}, {"method": "vcm", "offset_radius": np.inf},
    {"method": "vcm", "offset_radius": 1, "convolution_radius": -0.1},
])
def test_rejects_unsafe_or_mismatched_controls(kwargs):
    with pytest.raises((ValueError, TypeError)):
        pointset_normal_estimation(sphere(), **kwargs)


@pytest.mark.parametrize("mode", ["jet", "vcm"])
def test_duplicate_points_rejected(mode):
    p = sphere()
    p[0] = p[1]
    kwargs = {"offset_radius": 0.4} if mode == "vcm" else {}
    with pytest.raises(ValueError, match="distinct"):
        pointset_normal_estimation(p, method=mode, **kwargs)


def test_vcm_estimates_planar_interior_normals():
    p = parabola()
    p[:, 2] = 0
    points, normals = pointset_normal_estimation(p, method="vcm", offset_radius=0.28)
    interior = (np.abs(points[:, 0]) <= 0.5) & (np.abs(points[:, 1]) <= 0.4)
    assert interior.any() and len(points) == len(p)
    assert np.min(np.abs(normals[interior, 2])) > 0.99


def test_vcm_rejects_collinear_points_before_native_voronoi():
    p = np.column_stack((np.arange(8), np.zeros((8, 2))))
    with pytest.raises(ValueError, match="non-collinear"):
        pointset_normal_estimation(p, method="vcm", offset_radius=0.4)
