import numpy as np
import pytest

from compas.geometry import Box
from sindre_cgal.subdivision import mesh_subdivide_catmull_clark
from sindre_cgal.subdivision import mesh_subdivide_loop
from sindre_cgal.subdivision import mesh_subdivide_sqrt3


def test_subdivision_methods():
    """Test all three subdivision methods on a simple box mesh."""
    # Create test box
    box = Box.from_diagonal(([0, 0, 0], [1, 1, 1]))

    # Test Catmull-Clark on quad mesh
    V1, F1 = box.to_vertices_and_faces(triangulated=False)
    V1_subd, F1_subd = mesh_subdivide_catmull_clark((V1, F1), k=1)
    assert isinstance(V1_subd, np.ndarray)
    assert isinstance(F1_subd, np.ndarray)
    assert V1_subd.shape[1] == 3  # Check vertex dimension
    assert len(F1_subd) > len(F1)  # Should have more faces after subdivision

    # Test Loop on triangle mesh
    V2, F2 = box.to_vertices_and_faces(triangulated=True)
    V2_subd, F2_subd = mesh_subdivide_loop((V2, F2), k=1)
    assert isinstance(V2_subd, np.ndarray)
    assert isinstance(F2_subd, np.ndarray)
    assert V2_subd.shape[1] == 3  # Check vertex dimension
    assert len(F2_subd) > len(F2)  # Should have more faces after subdivision

    # Test Sqrt3 on triangle mesh
    V3, F3 = box.to_vertices_and_faces(triangulated=True)
    V3_subd, F3_subd = mesh_subdivide_sqrt3((V3, F3), k=1)
    assert isinstance(V3_subd, np.ndarray)
    assert isinstance(F3_subd, np.ndarray)
    assert V3_subd.shape[1] == 3  # Check vertex dimension
    assert len(F3_subd) > len(F3)  # Should have more faces after subdivision


def test_catmull_clark_mixed_face_sizes():
    V = np.array([[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [-1., 0.5, 0.]])
    F = [[0, 1, 2, 3], [0, 3, 4]]
    vertices, faces = mesh_subdivide_catmull_clark((V, F))
    assert faces.shape == (7, 4)
    assert np.all((faces >= 0) & (faces < len(vertices)))
    copy_v, copy_f = mesh_subdivide_catmull_clark((V, F), k=0)
    np.testing.assert_array_equal(copy_v, V)
    assert not np.shares_memory(copy_v, V)
    assert copy_f == F and copy_f is not F


@pytest.mark.parametrize(("faces", "error"), [
    ([[0, 1, 2**32]], ValueError),
    ([[0, 1, -1]], ValueError),
    ([[0, 1, 1]], ValueError),
    ([[0, 1, 2.5]], TypeError),
])
def test_catmull_clark_does_not_coerce_bad_indices(faces, error):
    with pytest.raises(error):
        mesh_subdivide_catmull_clark((np.eye(3), faces))

def triangulate_for_measure(vertices, faces):
    """把平面凸多边形扇分后独立计算面积及有向体积。"""
    tri = np.array([vertices[[ring[0], ring[i], ring[i + 1]]]
                    for ring in faces for i in range(1, len(ring) - 1)])
    a, b, c = np.moveaxis(tri, 1, 0)
    area = np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2
    volume = (a * np.cross(b, c)).sum() / 6
    return area, volume


@pytest.mark.parametrize("k", [1, 2])
def test_catmull_clark_linear_closed_cube_keeps_geometry(k):
    vertices = np.array([[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.],
                         [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]])
    faces = np.array([[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4],
                      [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]])
    refined, quads = mesh_subdivide_catmull_clark((vertices, faces), k=k, preserve_geometry=True)
    assert quads.shape == (6 * 4**k, 4)
    assert set(map(tuple, vertices)) <= set(map(tuple, refined))
    area0, volume0 = triangulate_for_measure(vertices, faces)
    area1, volume1 = triangulate_for_measure(refined, quads)
    assert area1 == pytest.approx(area0) and area0 == pytest.approx(6)
    assert volume1 == pytest.approx(volume0) and abs(volume0) == pytest.approx(1)
    edges = np.sort(np.column_stack((quads.ravel(), np.roll(quads, -1, axis=1).ravel())), axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    assert np.all(counts == 2)
    default, default_faces = mesh_subdivide_catmull_clark((vertices, faces), k=k)
    explicit, explicit_faces = mesh_subdivide_catmull_clark((vertices, faces), k=k, preserve_geometry=False)
    np.testing.assert_array_equal(default, explicit)
    np.testing.assert_array_equal(default_faces, explicit_faces)
    assert not set(map(tuple, vertices)) <= set(map(tuple, default))


def test_catmull_clark_linear_open_ragged_keeps_geometric_surface():
    vertices = np.array([[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [-1., 0.5, 0.]])
    faces = [[0, 1, 2, 3], [0, 3, 4]]
    refined, quads = mesh_subdivide_catmull_clark((vertices, faces), preserve_geometry=np.bool_(True))
    assert quads.shape == (7, 4)
    expected = set(map(tuple, vertices))
    expected.update(tuple((vertices[a] + vertices[b]) / 2) for ring in faces
                    for a, b in zip(ring, ring[1:] + ring[:1]))
    expected.update(tuple(np.mean(vertices[ring], axis=0)) for ring in faces)
    assert set(map(tuple, refined)) == expected
    assert triangulate_for_measure(refined, quads)[0] == pytest.approx(1.5)
    copy_v, copy_f = mesh_subdivide_catmull_clark((vertices, faces), k=0, preserve_geometry=True)
    np.testing.assert_array_equal(copy_v, vertices)
    assert not np.shares_memory(copy_v, vertices)
    assert copy_f == faces and copy_f is not faces


def test_catmull_clark_linear_thin_face_and_validation():
    vertices = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1e-10, 0.]])
    refined, quads = mesh_subdivide_catmull_clark((vertices, [[0, 1, 2]]), preserve_geometry=True)
    assert quads.shape == (3, 4)
    np.testing.assert_allclose(triangulate_for_measure(refined, quads)[0], 5e-11, rtol=1e-12, atol=0)
    with pytest.raises(ValueError, match="Face index"):
        mesh_subdivide_catmull_clark((vertices, [[0, 1, 3]]), preserve_geometry=True)
    with pytest.raises(TypeError, match="boolean"):
        mesh_subdivide_catmull_clark((vertices, [[0, 1, 2]]), preserve_geometry=1)


@pytest.mark.parametrize("k", [0, 1, 2])
def test_loop_native_linear_keeps_vertices_and_surface(k):
    V = np.array([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]])
    F = np.array([[0, 1, 2]])
    vertices, faces = mesh_subdivide_loop((V, F), k=k, preserve_geometry=True)
    assert faces.shape == (4**k, 3)
    assert set(map(tuple, V)) <= set(map(tuple, vertices))
    assert triangulate_for_measure(vertices, faces)[0] == pytest.approx(2)
    if k == 1:
        assert set(map(tuple, vertices)) == set(map(tuple, V)) | {(1., 0., 0.), (1., 1., 0.), (0., 1., 0.)}
        default, default_f = mesh_subdivide_loop((V, F))
        explicit, explicit_f = mesh_subdivide_loop((V, F), preserve_geometry=False)
        np.testing.assert_array_equal(default, explicit)
        np.testing.assert_array_equal(default_f, explicit_f)
        assert not set(map(tuple, V)) <= set(map(tuple, default))


@pytest.mark.parametrize("faces", [
    [[0, 1, 3]], [[0, 1, 1]], [[0, 1, 2, 0]], [[0., 1., 2.]],
    [[0, 1, 2**32]], [[0, 1, 2], [0, 1, 2]],
])
def test_loop_linear_rejects_invalid_faces(faces):
    with pytest.raises(ValueError):
        mesh_subdivide_loop((np.eye(3), faces), preserve_geometry=True)
