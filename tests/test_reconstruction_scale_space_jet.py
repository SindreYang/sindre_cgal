"""固定 CGAL Jet 配置，验证尺度空间输出和原始行号对应。"""

import numpy as np
import pytest

from sindre_cgal.reconstruction import scale_space_surface_reconstruction


def grid(noise=False):
    x, y = np.meshgrid(np.arange(9.0), np.arange(8.0))
    z = 0.12 * (-1.0) ** (x + y) if noise else np.zeros_like(x)
    return np.column_stack((x.ravel(), y.ravel(), z.ravel()))


def edges_of(faces):
    directed = np.concatenate((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]))
    undirected = np.sort(directed, axis=1)
    edges, reverse_indices, incidences = np.unique(
        undirected, axis=0, return_inverse=True, return_counts=True
    )
    balance = np.bincount(reverse_indices, weights=np.where(directed[:, 0] < directed[:, 1], 1, -1))
    assert np.all(balance[incidences == 2] == 0)
    return edges, incidences


def assert_grid_disk(points, faces):
    # 等距查询及共圆单元不规定面顺序、绕序起点或方格对角线。
    # 不比较逐面序列，而是核对完整边界、原行号及投影覆盖。
    assert faces.shape == (112, 3) and faces.dtype == np.int32
    assert len(np.unique(np.sort(faces, axis=1), axis=0)) == 112
    np.testing.assert_array_equal(np.unique(faces), np.arange(len(points)))
    edges, incidences = edges_of(faces)
    assert np.all(incidences <= 2)
    boundary = points[edges[incidences == 1], :2]
    assert len(boundary) == 30 and len(points) - len(edges) + len(faces) == 1
    assert np.all(np.abs(boundary[:, 0] - boundary[:, 1]).sum(axis=1) == 1)
    for axis, extent in ((0, 8), (1, 7)):
        constant = boundary[:, 0, axis] == boundary[:, 1, axis]
        assert np.all(np.isin(boundary[constant, 0, axis], [0, extent]))
    tri = points[faces]
    area2 = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])[:, 2]
    assert np.all(area2 > 0) or np.all(area2 < 0)
    assert np.abs(area2).sum() == 112


def test_jet_planar_preservation_default_and_original_rows():
    points = grid()
    before = points.copy()
    vertices, faces = scale_space_surface_reconstruction(points, smoother="jet")
    explicit, explicit_faces = scale_space_surface_reconstruction(points, smoother="jet", jet_neighbors=12)
    np.testing.assert_array_equal(points, before)
    np.testing.assert_allclose(vertices, before, atol=1e-12)
    np.testing.assert_array_equal(vertices, explicit)
    assert vertices.dtype == np.float64
    assert_grid_disk(before, faces)
    assert_grid_disk(before, explicit_faces)


def test_jet_reduces_noise_and_explicit_pca_is_still_default():
    points = grid(noise=True)
    vertices, _ = scale_space_surface_reconstruction(points, smoother="jet", iterations=2, jet_neighbors=np.int64(16))
    old_vertices, old_faces = scale_space_surface_reconstruction(points)
    pca_vertices, pca_faces = scale_space_surface_reconstruction(points, smoother="weighted_pca")
    assert np.std(vertices[:, 2]) < np.std(points[:, 2])
    assert not np.allclose(vertices, old_vertices)
    np.testing.assert_array_equal(old_vertices, pca_vertices)
    assert_grid_disk(points, old_faces)
    assert_grid_disk(points, pca_faces)


def fibonacci_sphere():
    index = np.arange(55)
    z = 1.0 - 2.0 * (index + 0.5) / len(index)
    angle = np.pi * (3.0 - np.sqrt(5.0)) * index
    r = np.sqrt(1.0 - z * z)
    return np.column_stack((r * np.cos(angle), r * np.sin(angle), z))


@pytest.mark.parametrize("radius,force_manifold", [(0.5, True), (2.0, False)])
def test_jet_with_explicit_alpha_radius(radius, force_manifold):
    points = fibonacci_sphere()
    vertices, faces = scale_space_surface_reconstruction(
        points, smoother="jet", mesher="alpha_shape", alpha_radius=radius,
        iterations=1, force_manifold=force_manifold
    )
    assert vertices.shape == points.shape and np.isfinite(vertices).all()
    assert faces.shape == (106, 3) and faces.dtype == np.int32
    assert len(np.unique(np.sort(faces, axis=1), axis=0)) == 106
    np.testing.assert_array_equal(np.unique(faces), np.arange(len(points)))
    edges, incidences = edges_of(faces)
    assert np.all(incidences == 2)
    assert len(points) - len(edges) + len(faces) == 2
    for coordinates in (points, vertices):
        tri = coordinates[faces]
        assert np.all(np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1) > 0)


def test_jet_alpha_force_manifold_may_remove_all_facets():
    with pytest.raises(RuntimeError, match="no triangles"):
        scale_space_surface_reconstruction(
            fibonacci_sphere(), smoother="jet", mesher="alpha_shape", alpha_radius=2.0,
            iterations=1, force_manifold=True
        )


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
