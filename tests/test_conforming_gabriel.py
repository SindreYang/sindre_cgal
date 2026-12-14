"""验证原生 Gabriel 细分不改变约束域的含义。"""

import numpy as np
import pytest

from sindre_cgal.triangulation import conforming_delaunay_triangulation

SQUARE = np.array([[0, 0], [4, 0], [4, 4], [0, 4]], dtype=float)


def test_gabriel_splits_delaunay_boundary_when_diameter_disk_is_encroached():
    """Delaunay 已满足，但底边的直径圆含一个内部点；Gabriel 必须细分。"""
    points = np.array([[2, 0.1]])
    old_v, old_f = conforming_delaunay_triangulation(SQUARE, points)
    default_v, default_f = conforming_delaunay_triangulation(SQUARE, points, criterion="delaunay")
    v, f = conforming_delaunay_triangulation(SQUARE, points, criterion="gabriel")
    np.testing.assert_array_equal(old_v, default_v)
    np.testing.assert_array_equal(old_f, default_f)
    # 固定 CGAL 6.2.1 的独立 C++ 对照：Delaunay 5V/4F，Gabriel 6V/5F。
    assert (len(old_v), len(old_f)) == (5, 4)
    assert (len(v), len(f)) == (6, 5)
    assert np.all(v[:, 2] == 0)
    assert {tuple(p) for p in np.vstack((SQUARE, points))} <= {tuple(p) for p in v[:, :2]}
    all_edges = np.sort(f[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    edges, counts = np.unique(all_edges, axis=0, return_counts=True)
    uv = v[edges[counts == 1], :2]
    delta0 = v[None, :, :2] - uv[:, None, 0, :]
    delta1 = v[None, :, :2] - uv[:, None, 1, :]
    # (p-a)·(p-b) < 0 正好是点位于开直径圆内的判据。
    assert np.min(np.sum(delta0 * delta1, axis=2)) >= -1e-12


def test_gabriel_preserves_hole_and_crossing_constraints():
    """外域减孔的面积不变，交叉线保留且闭合普通线不会挖孔。"""
    hole = np.array([[1, 1], [2, 1], [2, 2], [1, 2]], dtype=float)
    curves = [
        [(2.5, 0.5), (3.5, 0.5), (3.5, 1.5), (2.5, 1.5), (2.5, 0.5)],
        [(2.25, 1), (3.75, 1)],
    ]
    vertices, faces = conforming_delaunay_triangulation(SQUARE, holes=[hole], curves=curves, criterion="gabriel")
    triangles = vertices[faces]
    area = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])[:, 2] / 2
    assert np.all(area > 0)
    assert area.sum() == pytest.approx(15)
    center = triangles.mean(axis=1)
    assert not np.any(((center[:, :2] > 1) & (center[:, :2] < 2)).all(axis=1))
    points = {tuple(p) for p in vertices[:, :2]}
    assert {(2.5, 1), (3.5, 1)} <= points


@pytest.mark.parametrize("criterion", ["unknown", False, None])
def test_conforming_rejects_unknown_criterion(criterion):
    with pytest.raises(ValueError, match="criterion"):
        conforming_delaunay_triangulation(SQUARE, criterion=criterion)
