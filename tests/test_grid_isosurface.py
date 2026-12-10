import numpy as np
import pytest

from sindre_cgal.isosurfacing import get_grid_isosurface


@pytest.mark.parametrize("method,quads,width", [
    ("marching_cubes", False, 3),
    ("topological_marching_cubes", False, 3),
    ("dual_contouring", False, 3),
    ("dual_contouring", True, 4),
])
def test_closed_sphere_with_anisotropic_spacing(method, quads, width):
    origin = np.array([3, -2, 4])
    spacing = np.array([.18, .2, .16])
    center = np.array([4, -.7, 5.2])
    grid = origin[:, None, None, None] + spacing[:, None, None, None] * np.indices((13, 15, 16))
    scalar = np.sum((grid - center[:, None, None, None]) ** 2, axis=0)
    vertices, faces = get_grid_isosurface(
        scalar, .53**2, origin=origin, spacing=spacing, method=method, quads=quads,
    )
    assert len(vertices) > 100 and faces.shape[1] == width
    assert np.max(np.abs(np.linalg.norm(vertices - center, axis=1) - .53)) < .025
    assert np.min(faces) >= 0 and np.max(faces) < len(vertices)
    edges = np.stack((faces, np.roll(faces, -1, axis=1)), axis=-1).reshape(-1, 2)
    _, counts = np.unique(np.sort(edges, axis=-1), axis=0, return_counts=True)
    assert np.all(counts == 2)


@pytest.mark.parametrize("method", ["marching_cubes", "topological_marching_cubes", "dual_contouring"])
def test_plane_not_capped(method):
    values = np.indices((6, 7, 9))[0] - 2.25
    vertices, faces = get_grid_isosurface(values, method=method)
    assert len(faces)
    np.testing.assert_allclose(vertices[:, 0], 2.25)
    edges = np.stack((faces, np.roll(faces, -1, axis=1)), axis=-1).reshape(-1, 2)
    _, counts = np.unique(np.sort(edges, axis=-1), axis=0, return_counts=True)
    assert np.any(counts == 1)


def test_empty_respects_face_width():
    grid = np.indices((2, 3, 4))[0]
    v, f = get_grid_isosurface(grid, 10, method="dual_contouring", quads=True)
    assert v.shape == (0, 3) and f.shape == (0, 4)
    assert get_grid_isosurface(np.zeros_like(grid))[1].shape == (0, 3)


@pytest.mark.parametrize("values,kw", [
    (np.zeros((3, 1, 3)), {}),
    (np.zeros((3, 3)), {}),
    (np.full((2, 2, 2), np.nan), {}),
    (np.zeros((2, 2, 2)), {"spacing": (1, 0, 1)}),
    (np.zeros((2, 2, 2)), {"origin": (1e25, 0, 0)}),
    (np.zeros((2, 2, 2)), {"level": np.inf}),
    (np.zeros((2, 2, 2)), {"method": "unknown"}),
    (np.zeros((2, 2, 2)), {"quads": True}),
])
def test_bad_grid(values, kw):
    with pytest.raises(ValueError):
        get_grid_isosurface(values, **kw)


def test_contour_exactly_on_grid_plane():
    scalar = np.indices((6, 7, 8))[0] - 2
    v, f = get_grid_isosurface(scalar)
    assert len(f) > 0
    np.testing.assert_allclose(v[:, 0], 2)
    for quads in [True, False]:
        v, f = get_grid_isosurface(scalar, method="dual_contouring", quads=quads)
        assert len(f) > 0 and f.shape[1] == (4 if quads else 3)
        np.testing.assert_allclose(v[:, 0], 2, atol=.002)
        a, b, c = np.moveaxis(v[f[:, :3]], 1, 0)
        assert np.all(np.linalg.norm(np.cross(b-a, c-a), axis=1) > 0)
