"""Tests for COMPAS CGAL measure functionality."""

import numpy as np
import pytest
from sindre_cgal.measure import get_face_areas, get_mesh_normals, get_sharp_edges, get_face_component_ids
from compas.geometry import Box
from compas.datastructures import Mesh
from sindre_cgal.measure import mesh_area, mesh_volume, mesh_centroid


def test_area():
    """Test area computation with a unit cube."""
    box = Box.from_width_height_depth(1, 1, 1)
    mesh = Mesh.from_vertices_and_faces(*box.to_vertices_and_faces())
    mesh.quads_to_triangles()
    V, F = mesh.to_vertices_and_faces()

    # Unit cube has 6 faces, each 1x1 = total area of 6
    assert pytest.approx(mesh_area((V, F))) == 6.0


def test_volume():
    """Test volume computation with a unit cube."""
    box = Box.from_width_height_depth(1, 1, 1)
    mesh = Mesh.from_vertices_and_faces(*box.to_vertices_and_faces())
    mesh.quads_to_triangles()
    V, F = mesh.to_vertices_and_faces()

    # Unit cube has volume of 1
    assert pytest.approx(mesh_volume((V, F))) == 1.0


def test_centroid():
    """Test centroid computation with a unit cube."""
    box = Box.from_width_height_depth(1, 1, 1)
    mesh = Mesh.from_vertices_and_faces(*box.to_vertices_and_faces())
    mesh.quads_to_triangles()
    V, F = mesh.to_vertices_and_faces()

    # Centroid should be at origin (0,0,0)
    result = mesh_centroid((V, F))
    assert pytest.approx(result) == [0.0, 0.0, 0.0]



def test_per_face_geometry_and_edge_threshold():
    mesh = ([[0, 0, 0], [2, 0, 0], [0, 1, 0], [0, 0, 2]], [[0, 1, 2], [1, 0, 3]])
    np.testing.assert_allclose(get_face_areas(mesh), [1, 2])
    face, vertex = get_mesh_normals(mesh)
    np.testing.assert_allclose(face, [[0, 0, 1], [0, 1, 0]])
    np.testing.assert_allclose(np.linalg.norm(vertex, axis=1), 1)
    np.testing.assert_array_equal(get_sharp_edges(mesh, 30), [[0, 1]])
    assert get_sharp_edges(mesh, 120).shape == (0, 2)
    assert len(get_sharp_edges(mesh, 30, include_boundary=True)) == 5


def test_face_components_follow_input_order():
    v = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [3, 0, 0], [4, 0, 0], [3, 1, 0]]
    ids = get_face_component_ids((v, [[0, 1, 2], [4, 5, 6], [1, 0, 3]]))
    assert len(set(ids)) == 2
    assert ids[0] == ids[2] != ids[1]


@pytest.mark.parametrize("faces", [[[0., 1., 2.]], [[0, 1, 2**32]], [[0, 1, -1]], [[0, 0, 1]]])
def test_mesh_queries_reject_bad_faces(faces):
    with pytest.raises(ValueError):
        get_face_areas((np.eye(3), faces))


def test_mesh_queries_reject_bad_angle():
    with pytest.raises(ValueError, match="angle"):
        get_sharp_edges((np.eye(3), [[0, 1, 2]]), float("nan"))
