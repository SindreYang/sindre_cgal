"""欧氏/L∞原生拆分、来源保留和未裁剪解析 L∞ 图。"""

import numpy as np
import pytest

from sindre_cgal.segment_delaunay import SegmentDelaunayGraph2


@pytest.mark.parametrize("metric", ("euclidean", "linf"))
def test_native_segment_split_and_source_provenance(metric):
    segments = [[[0, 0], [4, 4]], [[0, 4], [4, 0]]]
    with pytest.raises(ValueError, match="intersect"):
        SegmentDelaunayGraph2(segments=segments, metric=metric)
    graph = SegmentDelaunayGraph2(segments=segments, metric=metric, intersections=True)
    assert graph.is_valid()
    a, offsets, source = graph.get_sites()
    assert len(a) == 9
    center = np.flatnonzero(np.all(a == [2, 2, 2, 2], axis=1))
    assert len(center) == 1
    assert list(source[offsets[center[0]]:offsets[center[0]+1]]) == [0, 1]
    assert graph.get_nearest([[2, 2]])[0] == center[0]
    assert len(graph.get_edges()) > 0
    with pytest.raises(ValueError, match="overlap"):
        SegmentDelaunayGraph2(segments=[[[0, 0], [3, 0]], [[2, 0], [4, 0]]], metric=metric, intersections=True)


@pytest.mark.parametrize("intersections", (False, True))
def test_linf_native_polychain_has_finite_pieces_and_unbounded_tails(intersections):
    points = [[0, 0], [3, 0], [4, 4], [0, 5], [1, 2]]
    graph = SegmentDelaunayGraph2(points, metric="linf", intersections=intersections)
    assert graph.is_valid()
    sites, kinds, offsets, xy, rays = graph.get_voronoi()
    assert len(offsets) == len(sites) + 1 and offsets[-1] == len(xy)
    assert len(kinds) == len(sites) == len(rays) and np.isfinite(xy).all()
    assert any(kinds == 0) and any(kinds > 0)
    assert np.isnan(rays[kinds == 0]).all()
    assert np.isfinite(rays[kinds > 0, 2:]).all()
