"""验证 TDS_2 真正翻边，不改原始外轮廓及无关面。"""

from collections import Counter

import numpy as np
import pytest

from compas_cgal.planar_edge_flip import flip_planar_triangulation_edge


SQUARE = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
TRIANGLES = np.array([[0, 1, 2], [0, 2, 3]])


def _outline(triangles):
    sides = Counter(tuple(sorted((f[i], f[(i + 1) % 3]))) for f in triangles for i in range(3))
    return {e for e, n in sides.items() if n == 1}


def _verify(faces, neighbors):
    assert faces.dtype == neighbors.dtype == np.int32
    expected_outer = _outline(faces)
    for i, row in enumerate(faces):
        for j, neighbor in enumerate(neighbors[i]):
            edge = tuple(sorted(row[[(j + 1) % 3, (j + 2) % 3]]))
            if neighbor < 0:
                assert neighbor == -1 and edge in expected_outer
            else:
                out = faces[neighbor]
                match = np.flatnonzero(neighbors[neighbor] == i)
                assert len(match) == 1
                k = match[0]
                np.testing.assert_equal(out[[(k + 1) % 3, (k + 2) % 3]], row[[(j + 2) % 3, (j + 1) % 3]])


def test_square_and_inverse_move():
    r = flip_planar_triangulation_edge(SQUARE, TRIANGLES, (2, 0))
    np.testing.assert_equal(r.affected_face_indices, [0, 1])
    np.testing.assert_equal(r.replacement_edge, [1, 3])
    assert {tuple(sorted(f)) for f in r.faces} == {(0, 1, 3), (1, 2, 3)}
    _verify(r.faces, r.face_neighbors)
    back = flip_planar_triangulation_edge(SQUARE, r.faces, r.replacement_edge)
    assert {tuple(sorted(f)) for f in back.faces} == {(0, 1, 2), (0, 2, 3)}
    _verify(back.faces, back.face_neighbors)


def test_connected_strip_with_untouched_faces_and_collinear_outer_edges():
    v = np.array([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [0.0, 1.0], [1.0, 1.0], [2.0, 1.0]])
    f = np.array([[4, 1, 2], [0, 4, 3], [2, 5, 4], [0, 1, 4]], dtype=np.uint64)
    before = f.copy()
    r = flip_planar_triangulation_edge(v, f, (0, 4))
    np.testing.assert_equal(r.affected_face_indices, [1, 3])
    np.testing.assert_equal(r.replacement_edge, [1, 3])
    np.testing.assert_equal(r.faces[[0, 2]], f[[0, 2]])
    assert _outline(r.faces) == _outline(f)
    _verify(r.faces, r.face_neighbors)
    np.testing.assert_equal(f, before)


def test_delaunay_not_forced_for_an_existing_skew_quadrilateral():
    v = np.array([[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 4.0]])
    r = flip_planar_triangulation_edge(v, TRIANGLES, (0, 2))
    assert set(r.replacement_edge) == {1, 3}
    _verify(r.faces, r.face_neighbors)


@pytest.mark.parametrize("edge", [(0, 1), (1, 3), (0, 0), (-1, 2), (0, 4), [0.0, 2.0], [0, 1, 2], np.array([0, 2**32], dtype=np.uint64)])
def test_invalid_or_noninterior_edges(edge):
    with pytest.raises(ValueError):
        flip_planar_triangulation_edge(SQUARE, TRIANGLES, edge)


def test_concave_neighborhood_fails_without_edit():
    v = np.array([[0.0, 0.0], [1.0, 0.0], [0.2, 0.2], [0.0, 1.0]])
    with pytest.raises(ValueError, match="strictly convex"):
        flip_planar_triangulation_edge(v, TRIANGLES, (0, 2))


@pytest.mark.parametrize(
    "faces",
    [
        np.array([[0, 1, 2], [0, 2, 3]], dtype=float),
        [[0, 1, 2], [0, 3, 2]],
        [[0, 0, 2], [0, 2, 3]],
        [[0, 1, 2], [0, 1, 2]],
        [[0, 1, 2], [0, 2, 4]],
        [[0, 1, 2]],
    ],
)
def test_invalid_triangle_inputs(faces):
    with pytest.raises(ValueError):
        flip_planar_triangulation_edge(SQUARE, faces, (0, 2))


def test_disjoint_and_hole_not_supported():
    v = np.vstack((SQUARE, SQUARE + 2))
    with pytest.raises(ValueError):
        flip_planar_triangulation_edge(v, np.vstack((TRIANGLES, TRIANGLES + 4)), (0, 2))
    v = np.vstack((SQUARE, SQUARE * 0.5 + 0.25))
    f = np.array([[i, (i + 1) % 4, 4 + i] for i in range(4)] + [[(i + 1) % 4, 4 + (i + 1) % 4, 4 + i] for i in range(4)])
    with pytest.raises(ValueError, match="disk"):
        flip_planar_triangulation_edge(v, f, (1, 4))


def test_rejects_overlapping_boundary_even_when_faces_all_ccw():
    theta = np.arange(5) * 4 * np.pi / 5
    vertices = np.r_[np.c_[np.cos(theta), np.sin(theta)], [[0.0, 0.0]]]
    faces = [[i, (i + 1) % 5, 5] for i in range(5)]
    with pytest.raises(ValueError, match="simple counterclockwise boundary"):
        flip_planar_triangulation_edge(vertices, faces, (1, 5))


@pytest.mark.parametrize("bad", [[np.inf, 0], [np.nan, 0], [0.0, 0.0]])
def test_rejects_nonfinite_or_duplicate_coordinates(bad):
    v = SQUARE.copy()
    v[-1] = bad
    with pytest.raises(ValueError):
        flip_planar_triangulation_edge(v, TRIANGLES, (0, 2))
