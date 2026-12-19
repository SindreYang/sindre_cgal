from fractions import Fraction

import numpy as np
import pytest

from sindre_cgal.planar_nef import PlanarNefSet


def rectangle(x0, x1, y0, y1, **kwargs):
    return PlanarNefSet.from_polygon([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], **kwargs)


def test_native_point_segment_extremes_and_relations():
    point = PlanarNefSet.from_point([0, 0])
    edge = PlanarNefSet.from_segment([[0, 0], [2, 2]])
    area = rectangle(0, 2, 0, 2)
    empty, plane = PlanarNefSet.empty(), PlanarNefSet.plane()
    assert empty.is_empty() and plane.is_plane()
    assert empty < point < edge < area < plane
    assert plane >= area > edge
    assert edge == PlanarNefSet.from_segment([[2, 2], [0, 0]])
    assert not (edge < edge)
    assert not (point == [0, 0])
    assert not ((~point).is_plane())
    assert edge.interior().is_empty() and edge.boundary() == edge
    assert (edge & point) == point
    with pytest.raises(ValueError):
        PlanarNefSet.from_segment([[1, 0], [1, 0]])
    with pytest.raises(ValueError):
        PlanarNefSet.from_point([float("inf"), 0])


def test_native_collection_polygon_join_and_polyline_skeleton():
    # 穿越而不贴边的两个环；共同区域不是异或的洞。
    a = [(0, 0), (3, 0), (3, 2), (0, 2)]
    b = [(1, 1), (4, 1), (4, 3), (1, 3)]
    region = PlanarNefSet.from_polygons([a, b[::-1]])
    expected = PlanarNefSet.from_polygon(a) | PlanarNefSet.from_polygon(b)
    assert region == expected
    lines = PlanarNefSet.from_polylines([[(-1, 0), (1, 0)], [(0, -1), (0, 1)], [(3, 4)]])
    np.testing.assert_array_equal(
        lines.contains([[0, 0], [0, .5], [.5, 0], [.5, .5], [3, 4], [3, 0]]),
        [True, True, True, False, True, False],
    )
    assert lines.interior().is_empty()
    assert PlanarNefSet.from_polygons([]).is_empty()
    assert PlanarNefSet.from_polylines([]).is_empty()
    with pytest.raises(ValueError):
        PlanarNefSet.from_polylines([[(0, 0), (0, 0)]])


def test_exact_location_boundary_rays_and_topology_incidence():
    region = rectangle(0, 2, 0, 2, closed=False) - rectangle(.5, 1.5, .5, 1.5)
    frame = region.get_topology()
    assert len([v for v in frame["vertices"] if v["point"] is None]) >= 4
    assert any(v["frame_ray"] is not None for v in frame["vertices"])
    assert any(f["holes"] for f in frame["faces"])
    vertex, vid, included = region.get_location((0, 0))
    assert (vertex, included) == ("vertex", False)
    assert frame["vertices"][vid]["point"] == (Fraction(0), Fraction(0))
    edge, eid, included = region.get_ray_hit((-1, 1), (1, 0), boundary=True)
    assert (edge, included) == ("halfedge", False)
    h = frame["halfedges"][eid]
    assert not h["frame"]
    assert frame["halfedges"][h["twin"]]["twin"] == eid
    assert frame["halfedges"][h["next"]]["source"] == h["target"]
    face, fid, included = region.get_ray_hit((-1, 1), (1, 0))
    assert (face, included) == ("face", True)
    assert frame["faces"][fid]["selected"]
    assert region.get_ray_hit((-1, 1), (-1, 0)) is None
    assert region.get_ray_hit((-1, 1), (-1, 0), boundary=True) is None
    assert PlanarNefSet.plane().get_ray_hit((0, 0), (1, 0), boundary=True) is None
    with pytest.raises(ValueError):
        region.get_ray_hit((0, 0), (0, 0))


def test_exploration_reports_exact_rational_intersections():
    segments = PlanarNefSet.from_polylines([[(0, 0), (1, 1)], [(0, 1), (1, -1)]])
    crossing = (Fraction(1, 3), Fraction(1, 3))
    assert any(v["point"] == crossing and v["selected"] for v in segments.get_topology()["vertices"])


def test_polyline_skeleton_attaches_isolated_points_to_their_exact_faces():
    cycle = [(0, 0), (4, 0), (4, 4), (0, 4), (0, 0)]
    lines = PlanarNefSet.from_polylines([cycle, [(2, 2)], [(6, 2)]])
    np.testing.assert_array_equal(lines.contains([(2, 2), (6, 2), (3, 2)]), [True, True, False])
    topology = lines.get_topology()
    for xy, frame in [((2, 2), False), ((6, 2), True)]:
        vid, vertex = next((i, v) for i, v in enumerate(topology["vertices"]) if v["point"] == xy)
        assert vertex["selected"] and vertex["halfedge"] is None
        face = topology["faces"][vertex["face"]]
        assert vid in face["isolated_vertices"] and not face["selected"]
        assert topology["halfedges"][face["outer"]]["frame"] == frame
