"""固定 CGAL Jet 配置，验证尺度空间输出和原始行号对应。"""

import numpy as np
import pytest

from sindre_cgal.reconstruction import scale_space_surface_reconstruction


def grid(noise=False):
    x, y = np.meshgrid(np.arange(9.0), np.arange(8.0))
    z = 0.12 * (-1.0) ** (x + y) if noise else np.zeros_like(x)
    return np.column_stack((x.ravel(), y.ravel(), z.ravel()))


def test_jet_planar_preservation_default_and_original_rows():
    points = grid()
    before = points.copy()
    vertices, faces = scale_space_surface_reconstruction(points, smoother="jet")
    explicit, explicit_faces = scale_space_surface_reconstruction(points, smoother="jet", jet_neighbors=12)
    np.testing.assert_array_equal(points, before)
    np.testing.assert_allclose(vertices, before, atol=1e-12)
    np.testing.assert_array_equal(vertices, explicit)
    np.testing.assert_array_equal(faces, explicit_faces)
    assert vertices.dtype == np.float64 and faces.dtype == np.int32
    assert len(faces) and faces.shape[1] == 3 and 0 <= faces.min() <= faces.max() < len(points)
    tri = before[faces]
    assert np.all(np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1) > 0)


def test_jet_reduces_noise_and_explicit_pca_is_still_default():
    points = grid(noise=True)
    vertices, _ = scale_space_surface_reconstruction(points, smoother="jet", iterations=2, jet_neighbors=np.int64(16))
    old_vertices, old_faces = scale_space_surface_reconstruction(points)
    pca_vertices, pca_faces = scale_space_surface_reconstruction(points, smoother="weighted_pca")
    assert np.std(vertices[:, 2]) < np.std(points[:, 2])
    assert not np.allclose(vertices, old_vertices)
    np.testing.assert_array_equal(old_vertices, pca_vertices)
    np.testing.assert_array_equal(old_faces, pca_faces)


def test_jet_with_explicit_alpha_radius():
    index = np.arange(55)
    z = 1.0 - 2.0 * (index + 0.5) / len(index)
    angle = np.pi * (3.0 - np.sqrt(5.0)) * index
    r = np.sqrt(1.0 - z * z)
    points = np.column_stack((r * np.cos(angle), r * np.sin(angle), z))
    vertices, faces = scale_space_surface_reconstruction(
        points, smoother="jet", mesher="alpha_shape", alpha_radius=2.0, iterations=1, force_manifold=True
    )
    assert vertices.shape == points.shape and np.isfinite(vertices).all()
    assert len(faces) and 0 <= faces.min() <= faces.max() < len(points)


@pytest.mark.parametrize("kwargs,error", [
    ({"smoother": "unknown"}, ValueError),
    ({"jet_neighbors": 12}, ValueError),
    ({"smoother": "jet", "jet_neighbors": True}, TypeError),
    ({"smoother": "jet", "jet_neighbors": 7.0}, TypeError),
    ({"smoother": "jet", "jet_neighbors": 5}, ValueError),
    ({"smoother": "jet", "jet_neighbors": 72}, ValueError),
    ({"smoother": "jet", "jet_neighbors": 2**31}, ValueError),
    ({"smoother": "jet", "smoothing_radius": 1.0}, ValueError),
    ({"smoother": "jet", "mesher": "alpha_shape"}, ValueError),
])
def test_jet_rejects_invalid_options(kwargs, error):
    with pytest.raises(error):
        scale_space_surface_reconstruction(grid(), **kwargs)


def test_jet_rejects_too_few_points_before_native_fit():
    with pytest.raises(ValueError, match="point count"):
        scale_space_surface_reconstruction(grid()[:6], smoother="jet")
