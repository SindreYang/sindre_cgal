"""圆弧表面扫掠不是排列或成对求交的替代品。"""
import numpy as np

from sindre_cgal.curved_sweep import (
    curves_intersect,
    get_curve_intersection_events,
    split_curves_at_intersections,
)


def test_geometric_sweep_tangent_splits_curved_and_straight_pieces():
    arcs = [[[-1, 0], [0, 1], [1, 0]]]
    segments = [[[-2, 1], [2, 1]]]
    assert curves_intersect(segments, arcs)
    np.testing.assert_allclose(get_curve_intersection_events(segments, arcs), [[0, 1]])
    kinds, geometry = split_curves_at_intersections(segments, arcs)
    assert np.count_nonzero(kinds) == 2
    assert np.count_nonzero(kinds == 0) == 2
    np.testing.assert_allclose(geometry[kinds != 0, -3:], [[0, 0, 1], [0, 0, 1]])


def test_overlap_multiple_and_shared_endpoint_policy():
    arc = [[-1, 0], [0, 1], [1, 0]]
    unique, _ = split_curves_at_intersections(arcs=[arc, arc])
    repeated, _ = split_curves_at_intersections(arcs=[arc, arc], multiple_overlaps=True)
    assert len(unique) == 1
    assert len(repeated) == 2
    assert not curves_intersect([[[1, 0], [2, 0]]], [arc])
    assert curves_intersect([[[1, 0], [2, 0]]], [arc], include_shared_endpoints=True)
    assert not curves_intersect(arcs=[arc], include_shared_endpoints=True)
