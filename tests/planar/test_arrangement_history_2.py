"""原生二维排列的编辑、开放边界、历史及叠加契约。"""
import numpy as np
import pytest

from sindre_cgal.arrangement_history import ArrangementHistory2


def test_arrangement_history_roundtrip_and_remove_merges():
    arrangement = ArrangementHistory2([[0, -2, 0, 2, 0]])
    (crossing,) = arrangement.insert_curves([[0, 0, -1, 0, 1]])
    assert crossing == 1
    history = arrangement.get_history()
    assert history.curve_edge_offsets.tolist() == [0, 2, 4]
    for i in range(2):
        for edge in history.curve_edge_ids[2*i:2*i+2]:
            assert history.edge_curve_ids[history.edge_curve_offsets[edge]] == i
    assert arrangement.locate([[0, 0]])[0, 0] == 0
    assert arrangement.remove_curve(crossing) == 2
    assert arrangement.get_geometry().primitives.shape == (1, 5)
    assert arrangement.locate([[0, 0]])[0, 0] == 1
    assert arrangement.is_valid()
    with pytest.raises(ValueError, match="Unknown"):
        arrangement.remove_curve(crossing)


def test_arrangement_history_adds_isolated_points_and_protects_explicit_cut():
    arrangement = ArrangementHistory2([[0, -2, 0, 2, 0]])
    arrangement.insert_points([[0, 0], [3, 3]])
    assert arrangement.locate([[0, 0], [3, 3]])[:, 0].tolist() == [0, 0]
    assert arrangement.get_history().curve_edge_offsets.tolist() == [0, 2]
    assert arrangement.remove_curve(0) == 2
    assert arrangement.locate([[0, 0], [3, 3]])[:, 0].tolist() == [0, 0]
    assert arrangement.get_geometry().primitives.shape == (0, 5)
    assert arrangement.is_valid()


def test_arrangement_history_native_open_boundaries_and_shared_origins():
    arrangement = ArrangementHistory2([[2, 0, 0, 1, 0], [1, 0, 0, 1, 0]])
    h = arrangement.get_history()
    assert len(h.curve_edge_ids) == 3
    assert sorted(np.diff(h.edge_curve_offsets).tolist()) == [1, 2]
    g = arrangement.get_geometry()
    assert np.all(g.primitives[:, 0] == 1)
    assert np.any(g.halfedges[:, :2] == -1)
    assert g.unbounded_faces.tolist() == [1, 1]
    assert arrangement.locate([[-50, 0], [1000, 0], [0, -1]])[:, 0].tolist() == [1, 1, 2]
    assert arrangement.remove_curve(1) == 0
    g = arrangement.get_geometry()
    assert g.primitives[:, 0].tolist() == [2]
    assert np.all(g.halfedges[:, :2] == -1)
    assert arrangement.is_valid()


def test_arrangement_native_overlay_preserves_both_dcel_and_curve_origins():
    left = ArrangementHistory2([[0, -1, 0, 1, 0]], points=[[3, 3]])
    right = ArrangementHistory2([[0, 0, -1, 0, 1]])
    out = left.overlay(right)
    arr = out.arrangement
    v = arr.locate([[0, 0], [3, 3]])[:, 1]
    assert out.vertex_origins[v[0], ::2].tolist() == [1, 1]
    assert out.vertex_origins[v[1], ::2].tolist() == [0, 2]
    assert sorted(tuple(row) for row in out.edge_origins[:, ::2]) == [(1, 2)]*2+[(2, 1)]*2
    assert out.face_origins[:, ::2].tolist() == [[2, 2]]
    assert out.curve_origins.tolist() == [[0, 0, 0], [1, 1, 0]]
    assert arr.is_valid()
    same = left.overlay(left)
    assert same.arrangement.get_history().edge_curve_ids.tolist() == [0, 1]
    assert same.arrangement.locate([[3, 3]])[0, 0] == 0
    assert same.arrangement.is_valid()
    assert left.get_history().curve_ids.tolist() == [0]


def test_invalid_arrangement_batch_does_not_insert_a_prefix():
    arrangement = ArrangementHistory2()
    with pytest.raises(ValueError, match="distinct"):
        arrangement.insert_curves([[0, -1, 0, 1, 0], [1, 0, 0, 0, 0]])
    assert arrangement.get_history().curve_ids.size == 0
    with pytest.raises(ValueError, match="finite"):
        arrangement.insert_points([[0, float("nan")]])
