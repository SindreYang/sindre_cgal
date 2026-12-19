"""合批回归：带孔非均匀边权、人工外框及可复用直骨架。"""

import numpy as np
import pytest

from sindre_cgal.straight_skeleton_2 import (
    StraightSkeleton2,
    arrange_offset_rings,
    get_outer_frame_margin,
    weighted_offset_polygon_with_holes,
)


OUT = np.asarray([[0, 0], [20, 0], [20, 20], [0, 20]], dtype=float)
# 顺时针。入边依次在底、左、顶、右边。
HOLE = np.asarray([[6, 6], [6, 14], [14, 14], [14, 6]], dtype=float)


def _box(ring):
    return np.r_[np.min(ring[:, :2], axis=0), np.max(ring[:, :2], axis=0)]


def test_exterior_native_graph_and_reusable_frame_and_margin():
    skel = StraightSkeleton2(OUT, max_offset=2)
    v, ids, edges, types = skel.get_graph(as_graph=False)
    assert len(v) > len(OUT) and len(edges) == len(types)
    assert set(edges.ravel()) <= set(ids)
    assert get_outer_frame_margin(OUT, 2) >= 2
    assert get_outer_frame_margin(OUT, 2, weights=[2] * 4) > 0
    for value in (0.5, 1.5):
        result = skel.get_offsets(value)
        assert len(result) == 1 and len(result[0]) == 1
        np.testing.assert_allclose(_box(result[0][0]), [-value, -value, 20 + value, 20 + value])
    with pytest.raises(ValueError, match="safety limit"):
        skel.get_offsets(2.1)


def test_weighted_inner_native_graph_and_hole_edge_identities():
    weights = [[1.0] * 4, [1.0, 2.0, 4.0, 8.0]]
    single = StraightSkeleton2(OUT, weights=[weights[0]])
    assert single.get_component_count() == 1
    assert len(single.get_graph(as_graph=False)[2]) > 0
    with_hole = StraightSkeleton2(OUT, [HOLE], weights=weights)
    v, _, _, _ = with_hole.get_graph(as_graph=False)
    assert all(any(np.all(v[:, :2] == point, axis=1)) for point in HOLE)
    result = with_hole.get_offsets(1)
    assert len(result) == 1 and len(result[0]) == 2
    np.testing.assert_allclose(_box(result[0][0]), [1, 1, 19, 19])
    np.testing.assert_allclose(_box(result[0][1]), [5.5, 5, 14.125, 14.25])
    one_shot = weighted_offset_polygon_with_holes(OUT, [HOLE], 1, weights)
    np.testing.assert_allclose(_box(one_shot[0][1]), _box(result[0][1]))


def test_weighted_exterior_relocates_every_nonuniform_hole_weight():
    weights = [[1.0] * 4, [1.0, 2.0, 4.0, 8.0]]
    state = StraightSkeleton2(OUT, [HOLE], weights=weights, max_offset=2)
    assert state.get_component_count() == 2
    assert len(state.get_graph(component=1, as_graph=False)[2]) > 0
    outputs = state.get_offsets(1)
    assert len(outputs) == 1 and len(outputs[0]) == 2
    np.testing.assert_allclose(_box(outputs[0][0]), [-1, -1, 21, 21])
    np.testing.assert_allclose(_box(outputs[0][1]), [6.5, 7, 13.875, 13.75])
    one_shot = weighted_offset_polygon_with_holes(OUT, [HOLE], -1, weights)
    np.testing.assert_allclose(_box(one_shot[0][1]), _box(outputs[0][1]))
    # 同一几何边以不同点序提供；每条边应保持原速度。
    flipped = weighted_offset_polygon_with_holes(OUT, [HOLE[::-1]], -1, [weights[0], [1, 8, 4, 2]])
    np.testing.assert_allclose(_box(flipped[0][1]), _box(outputs[0][1]))


def test_native_offset_contour_grouping_keeps_hole_and_rejects_orphan():
    out = arrange_offset_rings([HOLE, OUT + [30, 0], OUT])
    assert sorted(len(item) for item in out) == [1, 2]
    pair = next(item for item in out if len(item) == 2)
    np.testing.assert_allclose(_box(pair[1]), [6, 6, 14, 14])
    with pytest.raises(ValueError, match="containing exterior"):
        arrange_offset_rings([HOLE, OUT + [30, 0]])
