"""检查 CGAL 半边合并只移除指定共享边与一个原始面。"""

from collections import Counter

import numpy as np
import pytest

from sindre_cgal.halfedge_face_join import join_coplanar_faces


SQUARE = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
TRI = [[0, 1, 2], [0, 2, 3]]


def _join(vertices, faces, edge):
    return join_coplanar_faces(vertices, np.cumsum([0, *map(len, faces)]), [i for f in faces for i in f], edge)


def _rings(r):
    return [r.face_vertices[a:b].tolist() for a, b in zip(r.face_offsets[:-1], r.face_offsets[1:])]


def _outline(f):
    sides = Counter((min(x, y), max(x, y)) for face in f for x, y in zip(face, np.roll(face, -1)))
    return {e for e, n in sides.items() if n == 1}


@pytest.mark.parametrize("edge", [[0, 2], [2, 0]])
def test_oriented_square_two_triangles(edge):
    r = _join(SQUARE, TRI, edge)
    assert _rings(r) == [[0, 1, 2, 3]]
    np.testing.assert_equal(r.merged_from, [0, 1])
    np.testing.assert_equal(r.source_face_indices, [0])
    assert _outline(TRI) == _outline(_rings(r))
    assert all(a.dtype == np.int32 for a in r)


def test_concave_join_two_quads_with_collinear_boundary():
    coords = np.array([[0, 0, 0], [2, 0, 0], [2, 1, 0], [1, 1, 0], [0, 1, 0], [1, 2, 0], [0, 2, 0]])
    faces = [[0, 1, 2, 3, 4], [4, 3, 5, 6]]
    r = _join(coords, faces, (3, 4))
    assert _rings(r) == [[0, 1, 2, 3, 5, 6, 4]]
    assert _outline(faces) == _outline(_rings(r))


def test_closed_cube_split_top_and_face_provenance():
    v = np.vstack((SQUARE, SQUARE + [0.0, 0.0, 1.0]))
    f = [[4, 5, 6], [0, 3, 2, 1], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7], [4, 6, 7]]
    r = _join(v, f, [4, 6])
    assert _rings(r) == [[4, 5, 6, 7], *f[1:-1]]
    np.testing.assert_equal(r.merged_from, [0, 6])
    np.testing.assert_equal(r.source_face_indices, np.arange(6))
    assert not _outline(_rings(r))


def test_unrelated_earlier_face_stays_first_and_output_sources_skip_deleted_row():
    f = [[4, 6, 5], [0, 2, 3], [0, 1, 2], [7, 9, 8]]
    v = np.r_[SQUARE, SQUARE[:3] + 3, SQUARE[:3] + 8]
    before = v.copy()
    r = _join(v, f, (2, 0))
    assert _rings(r) == [f[0], [0, 1, 2, 3], f[3]]
    np.testing.assert_equal(r.source_face_indices, [0, 1, 3])
    np.testing.assert_equal(r.merged_from, [1, 2])
    np.testing.assert_equal(v, before)


def test_exact_coplanarity_checks_nonaxis_aligned_plane_and_subnormal_delta():
    v = SQUARE.copy()
    v[:, 2] = v[:, 0] + 2 * v[:, 1]
    assert _rings(_join(v, TRI, (0, 2))) == [[0, 1, 2, 3]]
    v[3, 2] = np.nextafter(v[3, 2], np.inf)
    with pytest.raises(ValueError, match="coplanar"):
        _join(v, TRI, (0, 2))
    v = SQUARE.copy()
    v[3, 2] = np.nextafter(0.0, 1.0)
    with pytest.raises(ValueError, match="coplanar"):
        _join(v, TRI, (0, 2))


@pytest.mark.parametrize("bad", [[0.0, 1.0], [0, 1], [0, 3], [0, 0], [-1, 2], [0, 4], [0, 1, 2], np.array([0, 2**32], dtype=np.uint64)])
def test_invalid_edge_rejected(bad):
    with pytest.raises(ValueError):
        _join(SQUARE, TRI, bad)


@pytest.mark.parametrize(
    "faces",
    [
        [[0, 1, 2], [0, 3, 2]],
        [[0, 1, 2], [0, 0, 2]],
        [[0, 1, 2], [0, 1, 2]],
        [[0, 1, 2], [0, 2, 4]],
        [[0, 1, 2]],
    ],
)
def test_invalid_or_nonmanifold_mesh_rejected(faces):
    with pytest.raises(ValueError):
        _join(SQUARE, faces, (0, 2))


def test_rejects_shared_polyline_not_single_edge_or_isolated_vertex():
    v = np.r_[SQUARE, [[0.3, 0.2, 0.0], [0.5, 0.8, 0.0]]]
    with pytest.raises(ValueError):
        _join(v, [[0, 1, 2, 3, 4], [0, 5, 3, 2, 1]], (1, 2))
    with pytest.raises(ValueError, match="isolated vertices"):
        _join(v, TRI, (0, 2))


def test_crossed_merged_ring_rejected():
    v = np.array([[0, 0, 0], [2, 0, 0], [0, 2, 0], [2, 1, 0]])
    with pytest.raises(ValueError, match="simple polygon"):
        _join(v, [[0, 1, 2], [0, 2, 3]], (0, 2))


@pytest.mark.parametrize("offs", [[0.0, 3.0, 6.0], [0, 2, 6], [1, 3, 6], [0, 3, 8], [0, 3, 2, 6]])
def test_rejects_invalid_csr_offsets(offs):
    with pytest.raises(ValueError):
        join_coplanar_faces(SQUARE, offs, [0, 1, 2, 0, 2, 3], [0, 2])
