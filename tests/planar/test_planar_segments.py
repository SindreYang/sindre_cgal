"""扫描线与原生像素舍入，验证事件类型及源行号。"""
import numpy as np
import pytest

from sindre_cgal.planar_segments import get_segment_intersection_points
from sindre_cgal.planar_segments import has_segment_intersections
from sindre_cgal.planar_segments import snap_round_segments
from sindre_cgal.planar_segments import split_segments_at_intersections


def test_crossing_and_t_junction():
    segments = [[[0,0],[6,0]], [[2,-1],[2,1]], [[4,0],[4,3]]]
    assert has_segment_intersections(segments)
    np.testing.assert_array_equal(get_segment_intersection_points(segments), [[2,0],[4,0]])
    pieces = split_segments_at_intersections(segments)
    assert pieces.shape == (6,2,2)
    assert not has_segment_intersections(pieces)
    assert has_segment_intersections(pieces, include_shared_endpoints=True)


def test_shared_endpoints_optional():
    segments = [[[0,0],[2,2]], [[2,2],[3,1]]]
    assert not has_segment_intersections(segments)
    assert has_segment_intersections(segments, include_shared_endpoints=True)
    assert len(get_segment_intersection_points(segments)) == 0
    assert len(get_segment_intersection_points(segments, include_endpoints=True)) == 3
    assert len(split_segments_at_intersections(segments)) == 2


def test_overlap_multiplicity():
    segments = [[[0,0],[6,0]], [[2,0],[4,0]]]
    assert has_segment_intersections(segments)
    once = split_segments_at_intersections(segments)
    twice = split_segments_at_intersections(segments, keep_overlaps=True)
    assert len(once) == 3
    assert len(twice) == 4
    assert sum(np.array_equal(s, [[2,0],[4,0]]) for s in twice) == 2


@pytest.mark.parametrize("iterated", [False, True])
def test_snap_connects_crossing_and_preserves_source_direction(iterated):
    segments = [[[10,10],[0,0]], [[0,10],[10,0]], [[0.1,0.1],[0.2,0.2]]]
    a,b,c = snap_round_segments(segments, 1, iterated=iterated)
    np.testing.assert_equal(a[[0,-1]], [[10.5,10.5],[.5,.5]])
    np.testing.assert_equal(b[[0,-1]], [[.5,10.5],[10.5,.5]])
    np.testing.assert_equal(c, [[.5,.5]])
    assert (5.5,5.5) in set(map(tuple,a)).intersection(map(tuple,b))


def test_snap_negative_coordinates():
    [path] = snap_round_segments([[[-1.8, -.3], [-.2, -1.2]]], .5)
    np.testing.assert_equal(path[[0,-1]], [[-1.75,-.25],[-.25,-1.25]])


def test_empty_inputs():
    empty = np.empty((0,2,2))
    assert not has_segment_intersections(empty)
    assert get_segment_intersection_points(empty).shape == (0,2)
    assert split_segments_at_intersections(empty).shape == (0,2,2)
    assert snap_round_segments(empty, 1) == []


@pytest.mark.parametrize("fn,args", [
    (has_segment_intersections, ()),
    (get_segment_intersection_points, ()),
    (split_segments_at_intersections, ()),
    (snap_round_segments, (1,)),
])
def test_rejects_zero_length(fn,args):
    with pytest.raises(ValueError):
        fn([[[2,2],[2,2]]],*args)


@pytest.mark.parametrize("pixel", [0, -1, np.inf, 1e-200])
def test_rejects_invalid_pixels(pixel):
    with pytest.raises(ValueError):
        snap_round_segments([[[0,0],[1,1]]],pixel)


@pytest.mark.parametrize("iterated", [False, True])
def test_snap_round_integer_grid(iterated):
    segments = [[[-2.0, 0.0], [-0.25, 0.25]],
                [[-1.0, -1.0], [-0.75, -0.75]],
                [[0.0, 0.0], [0.25, 0.25]]]
    centers = snap_round_segments(segments, 2.0, iterated=iterated)
    indices = snap_round_segments(segments, 2.0, iterated=iterated, integer_grid=True)
    assert len(indices) == len(centers) == 3
    for index, center in zip(indices, centers):
        assert index.dtype == np.int64
        np.testing.assert_array_equal((index + 0.5) * 2.0, center)
    np.testing.assert_array_equal(indices[1], [[-1, -1]])
    np.testing.assert_array_equal(indices[2], [[0, 0]])
