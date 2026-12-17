"""球面直接/投影、带状态拓扑、准确定位与各原生对偶路径。"""

import numpy as np
import pytest

from sindre_cgal.spherical_triangulation import SphericalDelaunay

OCT = np.vstack((np.eye(3), -np.eye(3)))


def test_direct_mode_no_projection_exact_hit_and_near_hit():
    shape = SphericalDelaunay(OCT, mode="direct")
    assert shape.get_dimension() == 2 and shape.is_valid()
    ids, xyz = shape.get_vertices()
    np.testing.assert_array_equal(ids, np.arange(6))
    np.testing.assert_array_equal(xyz, OCT)
    assert shape.get_location([1, 0, 0])[0] == "vertex"
    assert shape.get_location([1, 1e-9, 0])[0] == "too_close"
    assert shape.get_location([10, 0, 0])[0] == "not_on_sphere"
    with pytest.raises(ValueError, match="not on"):
        shape.insert([10, 0, 0])
    projected = SphericalDelaunay(2 * OCT, mode="projected")
    np.testing.assert_allclose(projected.get_vertices()[1], OCT)


def test_native_topology_updates_and_does_not_reuse_vertex_ids():
    shape = SphericalDelaunay(OCT)
    top = shape.get_topology()
    assert top.faces.shape == top.neighbors.shape == (8, 3)
    assert top.edges.shape == (12, 2)
    assert not np.any(top.ghost_faces) and not np.any(top.edge_types)
    idx = shape.insert([1, 1, 1])
    assert idx == 6 and idx in shape.get_topology().faces
    shape.remove(idx)
    assert shape.is_valid() and idx not in shape.get_topology().faces
    assert shape.insert([1, 1, 1]) == 7


def test_native_distinct_primal_dual_arcs_chord_and_dual_vertices():
    shape = SphericalDelaunay(OCT)
    np.testing.assert_allclose(shape.get_voronoi_vertex([0, 1, 2], on_sphere=False), np.ones(3) / 3)
    np.testing.assert_allclose(shape.get_voronoi_vertex([0, 1, 2]), np.ones(3) / np.sqrt(3))
    chord = shape.get_dual_chord(0, 1)
    assert chord.shape == (2, 3)
    np.testing.assert_allclose(np.linalg.norm(chord, axis=1), np.ones(2) / np.sqrt(3))
    dual = shape.get_dual_arc(0, 1)
    primal = shape.get_primal_arc(0, 1)
    assert dual.radius == pytest.approx(1)
    assert primal.radius == pytest.approx(1)
    assert set(map(tuple, np.round(primal.endpoints, 10))) == {(1., 0., 0.), (0., 1., 0.)}
    assert not np.allclose(chord, dual.endpoints)
    with pytest.raises(ValueError, match="not an edge"):
        shape.get_primal_arc(0, 3)


def test_conflict_query_clears_cgal_face_flags_before_next_query_or_insert():
    shape = SphericalDelaunay(OCT)
    faces, edges = shape.get_conflicts([1, 1, 1])
    assert len(faces) > 0 and len(edges) >= 3
    again = shape.get_conflicts([1, 1, 1])
    np.testing.assert_array_equal(again[0], faces)
    np.testing.assert_array_equal(again[1], edges)
    assert shape.insert([1, 1, 1]) == 6 and shape.is_valid()
