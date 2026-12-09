import numpy as np
import pytest

from compas_cgal.reconstruction import advancing_front_surface_reconstruction


def test_advancing_front_reconstructs_planar_patch():
    # 有意打乱点序，确保返回的是原始输入行号而不是三角剖分内部编号。
    points = np.array([[1, 1, 0], [0, 0, 0], [0, 1, 0], [1, 0, 0]], dtype=float)
    original = points.copy()
    triangles = advancing_front_surface_reconstruction(points, radius_ratio_bound=4.0, beta=0.45)
    assert triangles.shape == (2, 3)
    assert triangles.dtype == np.int32
    np.testing.assert_array_equal(np.unique(triangles), np.arange(4))
    p, q, r = (points[triangles[:, i]] for i in range(3))
    z = np.cross(q - p, r - p)[:, 2]
    assert np.all(z > 0) or np.all(z < 0)
    assert np.abs(z).sum() == pytest.approx(2.0)
    np.testing.assert_array_equal(points, original)


def test_advancing_front_reconstructs_closed_convex_sample():
    points = np.array([
        [1., 0., 0.], [-1., 0., 0.], [0., 1., 0.],
        [0., -1., 0.], [0., 0., 1.], [0., 0., -1.],
    ])
    faces = advancing_front_surface_reconstruction(points)
    assert len(faces) == 8
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    edge_ids, counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
    assert len(edge_ids) == 12 and np.all(counts == 2)
    assert set(faces.ravel()) == set(range(len(points)))
    signs = np.bincount(
        np.unique(np.sort(edges, axis=1), axis=0, return_inverse=True)[1].ravel(),
        weights=np.where(edges[:, 0] < edges[:, 1], 1, -1),
    )
    assert np.all(signs == 0)


@pytest.mark.parametrize("points,expected", [
    (np.empty((0, 3)), "at least three"),
    (np.ones((6, 2)), "Nx3"),
    ([[0, 0, 0], [1, 0, 0], [0, np.inf, 0]], "finite"),
    ([[0, 0, 0], [1, 0, 0], [0, 0, 0]], "Duplicate"),
    ([[0, 0, 0], [1, 0, 0], [3, 0, 0]], "collinear"),
])
def test_advancing_front_rejects_invalid_point_sets(points, expected):
    with pytest.raises(ValueError, match=expected):
        advancing_front_surface_reconstruction(np.asarray(points))


@pytest.mark.parametrize("kwargs,key", [
    ({"beta": 0.0}, "beta"), ({"beta": np.pi / 2}, "beta"),
    ({"radius_ratio_bound": 0.0}, "radius_ratio_bound"),
    ({"radius_ratio_bound": np.inf}, "radius_ratio_bound"),
])
def test_advancing_front_rejects_invalid_parameters(kwargs, key):
    with pytest.raises(ValueError, match=key):
        advancing_front_surface_reconstruction([[0, 0, 0], [1, 0, 0], [0, 1, 0]], **kwargs)


def test_advancing_front_accepts_single_nondegenerate_triangle():
    faces = advancing_front_surface_reconstruction([[0, 0, 0], [2, 0, 0], [0, 1, 0]])
    assert faces.shape == (1, 3)
    np.testing.assert_array_equal(np.sort(faces[0]), [0, 1, 2])
