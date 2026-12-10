"""测试 Surface_mesh 原生多边形面环及顶点邻接，不借三角化。"""

import numpy as np
import pytest

from compas_cgal.polygon_mesh_connectivity import get_polygon_mesh_connectivity


def _query(v, faces):
    return get_polygon_mesh_connectivity(v, np.cumsum([0, *map(len, faces)]), [i for face in faces for i in face])


def _verify(result, faces):
    h, f, offset, vh = result
    assert all(a.dtype == np.int32 for a in result)
    assert h.shape[1] == 6
    ids = np.arange(len(h))
    np.testing.assert_equal(h[h[:, 2], 2], ids)
    np.testing.assert_equal(h[h[:, 2], :2], h[:, [1, 0]])
    np.testing.assert_equal(h[h[:, 3], 4], ids)
    np.testing.assert_equal(h[h[:, 4], 3], ids)
    np.testing.assert_equal(h[h[:, 3], 5], h[:, 5])
    np.testing.assert_equal(h[h[:, 3], 0], h[:, 1])
    p = 0
    for j, face in enumerate(faces):
        ring = f[p : p + len(face)]
        np.testing.assert_equal(h[ring, 0], face)
        np.testing.assert_equal(h[ring, 1], np.roll(face, -1))
        np.testing.assert_equal(h[ring, 3], np.roll(ring, -1))
        np.testing.assert_equal(h[ring, 5], j)
        p += len(face)
    np.testing.assert_equal(np.sort(vh), ids)
    assert len(f) == p
    for i in range(len(offset) - 1):
        outgoing = vh[offset[i] : offset[i + 1]]
        np.testing.assert_equal(h[outgoing, 0], i)
        if len(outgoing):
            np.testing.assert_equal(h[h[outgoing, 2], 3], np.roll(outgoing, -1))


def test_mixed_face_rings_provenance_and_shared_edge():
    v = np.array([[0, 0, 0], [1, 0, 0], [2, 1, 0], [1, 2, 0], [0, 1, 0.2], [2, -1, -1], [0, 0, 0]])
    faces = [[2, 3, 4, 0, 1], [0, 5, 1]]
    original = v.copy()
    result = _query(v, faces)
    _verify(result, faces)
    h = result.halfedges
    np.testing.assert_equal(h[h[result.face_halfedges[[3, 7]], 2], 5], [1, 0])
    boundary = np.flatnonzero(h[:, 5] == -1)
    assert len(boundary) == 6
    assert result.vertex_offsets[-2] == result.vertex_offsets[-1]
    np.testing.assert_equal(v, original)


CUBE = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]


@pytest.mark.parametrize("seed", range(8))
def test_closed_oriented_quad_cube_shuffled(seed):
    rnd = np.random.default_rng(seed)
    faces = [np.roll(CUBE[i], j).tolist() for j, i in enumerate(rnd.permutation(len(CUBE)))]
    result = _query(np.zeros((8, 3)), faces)  # 组合查询不会焊接同坐标顶点。
    _verify(result, faces)
    assert result.halfedges.shape == (24, 6)
    assert not np.any(result.halfedges[:, 5] == -1)
    np.testing.assert_equal(np.diff(result.vertex_offsets), 3)


def test_open_annulus_two_boundary_rings_plus_disconnected_triangle():
    faces = [[0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7], [8, 9, 10]]
    result = _query(np.zeros((11, 3)), faces)
    _verify(result, faces)
    h = result.halfedges
    unseen = set(np.flatnonzero(h[:, 5] == -1))
    sizes = []
    while unseen:
        start = node = min(unseen)
        n = 0
        while True:
            unseen.remove(node)
            n += 1
            node = h[node, 3]
            if node == start:
                break
        sizes.append(n)
    assert sorted(sizes) == [3, 4, 4]


@pytest.mark.parametrize("n", [0, 3])
def test_empty_and_isolated(n):
    result = _query(np.zeros((n, 3)), [])
    assert result.halfedges.shape == (0, 6)
    assert result.face_halfedges.shape == (0,)
    np.testing.assert_equal(result.vertex_offsets, np.zeros(n + 1))
    assert result.vertex_halfedges.shape == (0,)


@pytest.mark.parametrize(
    ("faces", "message"),
    [
        ([[0, 1, 2, 0]], "repeats"),
        ([[0, 1]], "at least three"),
        ([[0, 1, 9]], "index out of range"),
        ([[0, 1, 2], [1, 0, 2]], "Duplicate polygon"),
        ([[0, 1, 2], [0, 1, 3]], "consistent polygon winding"),
        ([[0, 1, 2], [1, 0, 3], [0, 1, 4]], "manifold"),
        ([[0, 1, 2], [0, 3, 4]], "manifold"),  # 蝴蝶结顶点：两扇只共享一点。
        (CUBE + [[0, 8, 9]], "manifold"),
    ],
)
def test_invalid_topology_rejected(faces, message):
    with pytest.raises(ValueError, match=message):
        _query(np.zeros((9 if len(faces) == 1 else 10, 3)), faces)


@pytest.mark.parametrize(
    ("offsets", "verts"),
    [
        ([], [0, 1, 2]),
        ([False, True], [0, 1, 2]),
        ([0.0, 3.0], [0, 1, 2]),
        ([0, 2], [0, 1, 2]),
        ([1, 3], [0, 1, 2]),
        ([0, 3, 2, 3], [0, 1, 2]),
        ([0, -1, 3], [0, 1, 2]),
        (np.array([0, 2**32], dtype=np.uint64), [0, 1, 2]),
        ([0, 3], [[0, 1, 2]]),
        ([0, 3], [0, 1.0, 2]),
        ([0, 3], [0, -1, 2]),
        ([0, 3], np.array([0, 1, 2**32], dtype=np.uint64)),
    ],
)
def test_packed_arrays_checked_before_native_int32(offsets, verts):
    with pytest.raises(ValueError):
        get_polygon_mesh_connectivity(np.zeros((3, 3)), offsets, verts)


def test_rejects_nonfinite_vertices():
    with pytest.raises(ValueError, match="finite"):
        _query([[0, 0, np.inf]], [])
