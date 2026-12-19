import numpy as np
import pytest

from sindre_cgal.point_geometry import convex_hull_indices
from sindre_cgal.point_geometry import tetrahedralize_points


TETRA = np.array([[0., 0, 0], [1., 0, 0], [0., 1, 0], [0., 0, 1]])


def test_hull_2d_returns_ccw_source_indices():
    points = np.array([[.2, .2], [1, 1], [0, 1], [0, 0], [1, 0], [1, 1]])
    np.testing.assert_array_equal(convex_hull_indices(points), [1, 2, 3, 4])


@pytest.mark.parametrize(("points", "expected"), [
    (np.empty((0, 2)), []),
    ([[2, 0]], [0]),
    ([[0, 0], [1, 0], [2, 0], [0, 0]], [0, 2]),
])
def test_hull_2d_degenerate_points(points, expected):
    np.testing.assert_array_equal(convex_hull_indices(points), expected)


def test_hull_3d_uses_original_indices_and_excludes_interior():
    points = np.vstack((TETRA, [.1, .1, .1], TETRA[0]))
    faces = convex_hull_indices(points)
    assert faces.shape == (4, 3)
    assert set(map(tuple, np.sort(faces, axis=1))) == {
        (0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3),
    }
    tri = points[faces]
    normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    assert np.all(np.einsum("ij,ij->i", normals, points[4] - tri[:, 0]) < 0)


def test_delaunay_3d_tetrahedra_preserve_positive_volume():
    points = np.vstack((TETRA, [.1, .1, .1], TETRA[0]))
    cells = tetrahedralize_points(points)
    assert cells.shape == (4, 4)
    assert 5 not in cells
    tetra = points[cells]
    six_volumes = np.linalg.det(tetra[:, 1:] - tetra[:, :1])
    assert np.all(six_volumes > 0)
    np.testing.assert_allclose(six_volumes.sum(), 1)


def test_regular_3d_keeps_highest_weight_at_duplicate_site():
    points = np.vstack((TETRA, TETRA[0]))
    cells = tetrahedralize_points(points, weights=[0, 0, 0, 0, 1])
    assert cells.shape == (1, 4)
    assert set(cells[0]) == {1, 2, 3, 4}


@pytest.mark.parametrize("operation", [convex_hull_indices, tetrahedralize_points])
def test_3d_operations_reject_coplanar_input(operation):
    with pytest.raises(ValueError, match="noncoplanar"):
        operation([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]])


def test_regular_3d_rejects_invalid_weight_array():
    with pytest.raises(ValueError, match="one weight"):
        tetrahedralize_points(TETRA, weights=[0])
    with pytest.raises(ValueError, match="finite"):
        tetrahedralize_points(TETRA, weights=[0, 0, 0, np.nan])
