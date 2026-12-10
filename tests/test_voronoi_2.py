import numpy as np
import pytest

from sindre_cgal.voronoi_2 import VoronoiDiagram2


def extract(query):
    dims, offsets, sites = query
    return dims.tolist(), [sites[a:b].tolist() for a, b in zip(offsets[:-1], offsets[1:])]


def test_triangle_returns_three_outward_rays_and_vertex_incidence():
    vd = VoronoiDiagram2([[0, 0], [2, 0], [0, 2]])
    g = vd.get_geometry()
    np.testing.assert_array_equal(g.vertices, [[1, 1]])
    np.testing.assert_array_equal(g.rays, [[0, 0, 1], [0, 0, 2], [0, 1, 2]])
    np.testing.assert_allclose(g.ray_directions, [[0, -1], [-1, 0], [np.sqrt(.5), np.sqrt(.5)]])
    np.testing.assert_array_equal(g.vertex_site_offsets, [0, 3])
    np.testing.assert_array_equal(g.vertex_sites, [0, 1, 2])
    assert g.segments.shape == (0, 4) and g.lines.shape == (0, 2)
    assert extract(vd.locate([[1, 1], [1, -5], [2, .3], [4, 4]])) == (
        [0, 1, 2, 1], [[0, 1, 2], [0, 1], [1], [1, 2]],
    )


def test_many_cocircular_sites_have_one_vertex_and_no_zero_length_edges():
    points = np.array([[5, 0], [4, 3], [0, 5], [-4, 3], [-5, 0], [-4, -3], [0, -5], [4, -3]])
    vd = VoronoiDiagram2(np.vstack([points, points[[3, 6]]]))
    g = vd.get_geometry()
    np.testing.assert_array_equal(g.vertices, [[0, 0]])
    assert g.segments.shape == (0, 4) and g.rays.shape == (8, 3)
    np.testing.assert_array_equal(g.representatives, [0, 1, 2, 3, 4, 5, 6, 7, 3, 6])
    np.testing.assert_array_equal(g.vertex_sites, np.arange(8))
    assert extract(vd.locate([[0, 0], points[3]])) == ([0, 2], [list(range(8)), [3]])


def test_collinear_lines_and_aliases():
    vd = VoronoiDiagram2([[0, 4], [0, 0], [0, 2], [0, 2]])
    g = vd.get_geometry()
    assert g.vertices.shape == (0, 2) and g.rays.shape == (0, 3)
    np.testing.assert_array_equal(g.lines, [[0, 2], [1, 2]])
    np.testing.assert_array_equal(g.line_geometry, [[0, 3, 1, 0], [0, 1, 1, 0]])
    np.testing.assert_array_equal(g.representatives, [0, 1, 2, 2])
    assert extract(vd.locate([[100, 3], [-5, 1], [-1000, 5]])) == ([1, 1, 2], [[0, 2], [1, 2], [0]])


def test_single_point_owns_plane_and_empty_has_no_owner():
    vd = VoronoiDiagram2(np.empty((0, 2)))
    g = vd.get_geometry()
    assert g.vertices.shape == (0, 2) and g.line_geometry.shape == (0, 4)
    assert g.vertex_site_offsets.tolist() == [0] and len(g.representatives) == 0
    assert extract(vd.locate([[0, 0]])) == ([-1], [[]])
    assert extract(vd.locate(np.empty((0, 2)))) == ([], [])
    vd = VoronoiDiagram2([[1, 0], [1, 0]])
    assert extract(vd.locate([[-1e100, 1e100]])) == ([2], [[0]])


def test_bounded_segments_and_incident_sites_define_central_cell():
    points = np.array([[-2, -2], [2, -2], [2, 2], [-2, 2], [0, 0]])
    vd = VoronoiDiagram2(points)
    g = vd.get_geometry()
    np.testing.assert_array_equal(g.vertices, [[-2, 0], [0, -2], [0, 2], [2, 0]])
    assert g.segments.shape == (4, 4) and g.rays.shape == (4, 3)
    assert np.all(g.segments[:, 3] == 4)
    per_vertex = [g.vertex_sites[a:b].tolist() for a, b in zip(g.vertex_site_offsets[:-1], g.vertex_site_offsets[1:])]
    assert per_vertex == [[0, 3, 4], [0, 1, 4], [2, 3, 4], [1, 2, 4]]
    assert extract(vd.locate([[-1, -1], [0, 0]])) == ([1, 2], [[0, 4], [4]])


def test_random_queries_and_edge_equidistance():
    rng = np.random.default_rng(917)
    sites = rng.uniform(-5, 5, (210, 2))
    q = rng.uniform(-10, 10, (1200, 2))
    vd = VoronoiDiagram2(sites)
    g = vd.get_geometry()
    assert len(g.vertices) > 380 and len(g.segments) > 550
    dims, offsets, ids = vd.locate(q)
    np.testing.assert_array_equal(dims, np.full(len(q), 2))
    np.testing.assert_array_equal(ids, np.argmin(np.linalg.norm(q[:, None]-sites, axis=2), axis=1))
    np.testing.assert_array_equal(offsets, np.arange(len(q)+1))
    for v0, v1, a, b in g.segments:
        p = g.vertices[[v0, v1]]
        np.testing.assert_allclose(np.linalg.norm(p-sites[a], axis=1), np.linalg.norm(p-sites[b], axis=1), atol=3e-12)
    for (v, a, b), direction in zip(g.rays, g.ray_directions):
        np.testing.assert_allclose(np.dot(direction, sites[a]-sites[b]), 0, atol=1e-12)
        test = g.vertices[v] + 3*direction
        dist = np.linalg.norm(test-sites, axis=1)
        np.testing.assert_allclose(dist[[a,b]], dist.min(), atol=1e-12)


@pytest.mark.parametrize("bad", [[0, 0], [[0]], [[0, 0, 0]], [[0, np.nan]], [[0, np.inf]]])
def test_invalid_input_and_queries(bad):
    with pytest.raises(ValueError):
        VoronoiDiagram2(bad)
    vd = VoronoiDiagram2([[1, 0]])
    with pytest.raises(ValueError):
        vd.locate(bad)
