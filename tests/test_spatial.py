"""三角面空间查询的 Python 入口回归。"""
import numpy as np
import pytest

from sindre_cgal.spatial import TriangleAABBTree


def test_closest_points_keep_original_face_ids():
    vertices = np.array([[0., 0, 0], [1., 0, 0], [0., 1, 0], [0., 0, 2], [1., 0, 2], [0., 1, 2]])
    tree = TriangleAABBTree(vertices, [[3, 4, 5], [0, 1, 2]])
    vertices[:] = 20.
    closest, faces, distances = tree.get_closest_points([[0.25, 0.25, -1.], [0.25, 0.25, 2.5]])
    np.testing.assert_allclose(closest, [[0.25, 0.25, 0.], [0.25, 0.25, 2.]])
    np.testing.assert_array_equal(faces, [1, 0])
    np.testing.assert_allclose(distances, [1., 0.25])
    assert tree.get_closest_points(np.empty((0, 3)))[0].shape == (0, 3)


def test_segments_report_all_original_face_ids():
    vertices = [[0., 0, 0], [1., 0, 0], [0., 1, 0], [0., 0, 2], [1., 0, 2], [0., 1, 2]]
    tree = TriangleAABBTree(vertices, [[3, 4, 5], [0, 1, 2]])
    start = [[0.1, 0.1, -1.], [2., 2., -1.], [0., 0., 0.]]
    end = [[0.1, 0.1, 3.], [2., 2., 3.], [0., 0., -1.]]
    assert tree.get_segment_intersections(start, end) == [[0, 1], [], [1]]


def test_invalid_geometry_and_queries():
    with pytest.raises(ValueError, match="at least one triangle"):
        TriangleAABBTree(np.eye(3), np.empty((0, 3), dtype=np.int32))
    with pytest.raises(ValueError, match="degenerate"):
        TriangleAABBTree(np.zeros((3, 3)), [[0, 1, 2]])
    tree = TriangleAABBTree(np.eye(3), [[0, 1, 2]])
    with pytest.raises(ValueError, match="finite"):
        tree.get_closest_points([[0., np.inf, 0.]])
    with pytest.raises(ValueError, match="matching"):
        tree.get_segment_intersections(np.eye(3), [[0., 0., 0.]])
    with pytest.raises(ValueError, match="must differ"):
        tree.get_segment_intersections(np.eye(3), np.eye(3))
