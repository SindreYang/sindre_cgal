"""拆分非流形三角面集合的映射及拓扑回归。"""

from collections import Counter

import numpy as np
import pytest

from sindre_cgal.repair import detach_nonmanifold_triangle_soup


def _check_detachment(vertices, faces):
    """验证所有面角点和原始顶点 ID 可追踪，且不修改输入。"""
    v, f = np.array(vertices, copy=True), np.array(faces, dtype=np.int32, copy=True)
    out_v, out_f, source = detach_nonmanifold_triangle_soup(v, f)
    assert out_v.dtype == np.float64
    assert out_f.dtype == source.dtype == np.int32
    assert source.shape == (len(out_v),)
    np.testing.assert_array_equal(v, vertices)
    np.testing.assert_array_equal(f, faces)
    np.testing.assert_array_equal(source[:len(v)], np.arange(len(v)))
    np.testing.assert_array_equal(source[out_f], f)
    np.testing.assert_array_equal(out_v, v[source])
    return out_f, source


def test_manifold_noop_without_welding_or_losing_unused_vertices():
    v = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0],
         [0, 0, 0], [2, 0, 0], [2, 1, 0], [5, 5, 5]]
    f = [[0, 1, 2], [2, 1, 3], [4, 5, 6]]
    out_f, source = _check_detachment(v, f)
    np.testing.assert_array_equal(out_f, f)
    assert len(source) == len(v)


def test_shared_point_splits_two_fans():
    v = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]]
    out_f, source = _check_detachment(v, [[0, 1, 2], [0, 3, 4]])
    assert len(source) == len(v) + 1
    assert out_f[0, 0] != out_f[1, 0]


def test_same_direction_edge_is_split_and_faces_are_not_reversed():
    v = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, -1, 0]]
    out_f, source = _check_detachment(v, [[0, 1, 2], [0, 1, 3]])
    assert len(source) == len(v) + 2
    assert set(out_f[0]).isdisjoint(out_f[1])


def test_three_triangles_on_one_edge_keep_all_faces():
    v = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1]]
    out_f, _ = _check_detachment(v, [[0, 1, 2], [1, 0, 3], [0, 1, 4]])
    incidence = Counter(tuple(sorted((row[i], row[(i + 1) % 3]))) for row in out_f for i in range(3))
    assert max(incidence.values()) < 3


@pytest.mark.parametrize("v", [np.empty((0, 3)), np.eye(3)])
def test_empty_faces_preserve_points(v):
    out_f, source = _check_detachment(v, np.empty((0, 3), dtype=np.int32))
    assert out_f.shape == (0, 3)
    assert len(source) == len(v)


@pytest.mark.parametrize(
    "v,f",
    [
        (np.eye(3), [[0, 0, 2]]),
        ([[0, 0, 0], [1, 0, 0], [2, 0, 0]], [[0, 1, 2]]),
        (np.eye(3), [[0, 1, -1]]),
        (np.eye(3), [[0, 1, 3]]),
        (np.eye(3), [[0, 1, 2.0]]),
        (np.eye(3), np.array([[0, 1, 2**32]], dtype=np.uint64)),
        ([[np.nan, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 1, 2]]),
    ],
)
def test_invalid_inputs(v, f):
    with pytest.raises(ValueError):
        detach_nonmanifold_triangle_soup(v, f)
