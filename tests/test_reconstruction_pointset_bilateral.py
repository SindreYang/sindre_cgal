"""验证双边平滑的降噪、折边保护、法线归一化与逐行对应。"""
import numpy as np
import pytest

from compas_cgal.reconstruction import pointset_bilateral_smoothing


def plane():
    x, y = np.meshgrid(np.arange(10.0), np.arange(8.0))
    z = 0.15 * (-1.0) ** (x + y)
    points = np.column_stack((x.ravel(), y.ravel(), z.ravel()))
    normals = np.tile([0., 0., 1.], (len(points), 1))
    return points, normals


def test_bilateral_reduces_plane_noise_and_preserves_rows_and_inputs():
    points, normals = plane()
    p0, n0 = points.copy(), normals.copy()
    p, n = pointset_bilateral_smoothing(points, normals, iterations=3)
    assert p.dtype == n.dtype == np.float64
    assert p.shape == n.shape == points.shape
    np.testing.assert_array_equal(p[:, :2], points[:, :2])
    assert np.sqrt(np.mean(p[:, 2] ** 2)) < 0.05
    np.testing.assert_allclose(n, n0)
    np.testing.assert_array_equal(points, p0)
    np.testing.assert_array_equal(normals, n0)


def test_sharp_angle_protects_perpendicular_surface_crease():
    u, v = np.meshgrid(np.arange(1., 6.) * 0.15, np.arange(8.) * 0.2)
    u, v = u.ravel(), v.ravel()
    z = np.zeros_like(u)
    points = np.vstack([np.column_stack((u, v, z)), np.column_stack((z, v, u))])
    normals = np.repeat([[0., 0., 1.], [1., 0., 0.]], len(u), axis=0)
    sharp, ns = pointset_bilateral_smoothing(points, normals, neighbors=18, sharpness_angle=12)
    broad, _ = pointset_bilateral_smoothing(points, normals, neighbors=18, sharpness_angle=85)
    np.testing.assert_allclose(sharp, points, atol=1e-10)
    np.testing.assert_allclose(np.linalg.norm(ns, axis=1), 1)
    assert np.linalg.norm(broad - points, axis=1).max() > 0.005


def test_unit_normalization_handles_extreme_finite_scales_and_small_sets():
    points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    normals = np.array([[0., 0., 1e-280], [0., 0., 1e290], [0., 0., 6.]])
    p, n = pointset_bilateral_smoothing(points, normals, iterations=np.int64(2))
    np.testing.assert_allclose(p, points)
    np.testing.assert_allclose(n, [[0, 0, 1]] * 3)


def test_explicit_radius_with_sparse_neighborhood_produces_finite_output():
    points, normals = plane()
    p, n = pointset_bilateral_smoothing(points, normals, neighbors=4, neighbor_radius=0.2)
    assert np.isfinite(p).all()
    np.testing.assert_allclose(np.linalg.norm(n, axis=1), 1)


@pytest.mark.parametrize("kwargs", [
    {"neighbors": 1}, {"neighbors": True}, {"neighbors": 1.5},
    {"iterations": 0}, {"iterations": 2**31},
    {"neighbor_radius": 0}, {"neighbor_radius": np.inf}, {"neighbor_radius": 1e-250},
    {"sharpness_angle": 0}, {"sharpness_angle": 90}, {"sharpness_angle": np.nan},
])
def test_bilateral_rejects_invalid_parameters(kwargs):
    with pytest.raises((TypeError, ValueError)):
        pointset_bilateral_smoothing(*plane(), **kwargs)


@pytest.mark.parametrize("invalid", ["short", "bad_columns", "zero_normal", "inf_normal", "coincident", "empty"])
def test_bilateral_rejects_invalid_points_or_normals(invalid):
    points, normals = plane()
    if invalid == "short":
        normals = normals[:-1]
    elif invalid == "bad_columns":
        normals = normals[:, :-1]
    elif invalid == "zero_normal":
        normals[0] = 0
    elif invalid == "inf_normal":
        normals[0, 2] = np.inf
    elif invalid == "coincident":
        points[:] = 0
    elif invalid == "empty":
        points, normals = points[:0], normals[:0]
    with pytest.raises(ValueError):
        pointset_bilateral_smoothing(points, normals)
