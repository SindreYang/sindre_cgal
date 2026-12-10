import numpy as np
import pytest

from sindre_cgal.hyperbolic_triangulation import get_hyperbolic_delaunay


def test_small_interior_triangle_and_representative_rows():
    points = [[0, 0], [.25, 0], [0, .25], [-0., 0], [0, .25]]
    faces, edges, reps = get_hyperbolic_delaunay(points)
    np.testing.assert_array_equal(faces, [[0, 1, 2]])
    np.testing.assert_array_equal(edges, [[0, 1], [0, 2], [1, 2]])
    np.testing.assert_array_equal(reps, [0, 1, 2, 0, 2])
    assert faces.dtype == edges.dtype == reps.dtype == np.int32


@pytest.mark.parametrize("x", [.75, .875])
def test_euclidean_triangle_with_tangent_or_crossing_circumcircle(x):
    # x=.75 的外接圆内切单位圆；x=.875 的外接圆越出单位圆。
    points = [[.5, 0], [x, .25], [x, -.25]]
    faces, edges, reps = get_hyperbolic_delaunay(points)
    assert faces.shape == (0, 3)
    np.testing.assert_array_equal(edges, [[0, 1], [0, 2]])
    np.testing.assert_array_equal(reps, [0, 1, 2])


@pytest.mark.parametrize("n", [0, 1, 2, 9])
def test_degenerate_affine_dimension(n):
    p = np.c_[np.linspace(-.7, .7, n), np.zeros(n)]
    f, e, reps = get_hyperbolic_delaunay(p)
    assert f.shape == (0, 3) and e.shape == (0, 2)
    np.testing.assert_array_equal(reps, np.arange(n))


@pytest.mark.parametrize("points", [
    [[-1, 0]], [[0, 1]], [[1, 1]], [[.9, .5]],
    [[np.nan, 0]], [[0, np.inf]], [[4, 3]], [0, 0], [[0, 0, 0]],
])
def test_reject_invalid_disk_data(points):
    with pytest.raises(ValueError):
        get_hyperbolic_delaunay(points)


def test_exact_open_disk_accepts_point_adjacent_to_boundary():
    points = [[np.nextafter(1., 0.), 0], [0, .25], [0, -.25]]
    _, _, reps = get_hyperbolic_delaunay(points)
    np.testing.assert_array_equal(reps, [0, 1, 2])


def test_random_empty_circumcircles_and_disk_isometry():
    rng = np.random.default_rng(429)
    z = np.sqrt(rng.uniform(.001, .96, 160)) * np.exp(2j*np.pi*rng.random(160))
    points = np.c_[z.real, z.imag]
    faces, edges, reps = get_hyperbolic_delaunay(points)
    assert len(faces) > 250 and len(edges) > 400
    assert np.all(np.isin(faces, reps)) and np.all(np.isin(edges, reps))
    face_edges = np.sort(np.stack([faces, np.roll(faces, 1, axis=1)], axis=-1), axis=-1)
    assert set(map(tuple, face_edges.reshape(-1, 2))) <= set(map(tuple, edges))
    v = points[faces]
    local = v[:, 1:] - v[:, :1]
    assert np.all(np.linalg.det(local) > 0)
    centers = np.linalg.solve(2*local, np.sum(local**2, axis=2)[..., None])[..., 0] + v[:, 0]
    radii = np.linalg.norm(v[:, 0]-centers, axis=1)
    assert np.all(np.linalg.norm(centers, axis=1)+radii < 1.)
    assert np.all(np.linalg.norm(points[None]-centers[:, None], axis=2) >= radii[:, None]-1e-12)

    # 自同构保留双曲圆、空圆和邻接；普通欧氏 Delaunay 不具有此不变性。
    a = .18 - .15j
    mapped = (z-a)/(1-np.conjugate(a)*z)
    f2, e2, reps2 = get_hyperbolic_delaunay(np.c_[mapped.real, mapped.imag])
    np.testing.assert_array_equal(f2, faces)
    np.testing.assert_array_equal(e2, edges)
    np.testing.assert_array_equal(reps2, reps)
