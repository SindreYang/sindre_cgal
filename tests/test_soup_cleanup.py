"""验证三角面集合显式清理，不借用半边网格丢面。"""
import numpy as np
import pytest

from sindre_cgal.repair import clean_triangle_soup, orient_triangle_soup


def test_cleans_duplicates_degenerate_and_isolated_geometry():
    vertices = np.array([[0., 0, 0], [1., 0, 0], [0., 1, 0], [0., 0, 0], [2., 0, 0], [7., 7, 7]])
    faces = np.array([[0, 1, 2], [3, 1, 2], [0, 1, 4], [0, 3, 1]])
    v, f = clean_triangle_soup(vertices, faces)
    assert (len(v), len(f)) == (3, 1)
    np.testing.assert_allclose(np.cross(v[f[0, 1]] - v[f[0, 0]], v[f[0, 2]] - v[f[0, 0]]), [0, 0, 1])
    assert faces[1, 0] == 3 and len(vertices) == 6
    assert {tuple(p) for p in v} == {tuple(p) for p in vertices[:3]}


def test_opposing_faces_preserved_unless_requested():
    faces = [[0, 1, 2], [0, 2, 1]]
    assert len(clean_triangle_soup(np.eye(3), faces)[1]) == 2
    assert len(clean_triangle_soup(np.eye(3), faces, require_same_orientation=False)[1]) == 1


def test_empty_or_bad_indices():
    v, f = clean_triangle_soup(np.eye(3), np.empty((0, 3), dtype=np.int32))
    assert v.shape == f.shape == (0, 3)
    with pytest.raises(ValueError, match="out of bounds"):
        clean_triangle_soup(np.eye(3), [[0, 1, 3]])


def test_orient_triangle_soup_without_reindexing():
    v = [[0., 0, 0], [1., 0, 0], [0., 1, 0], [1., 1, 0]]
    f = np.array([[0, 1, 2], [1, 2, 3]])
    out = orient_triangle_soup(v, f)
    np.testing.assert_array_equal(f, [[0, 1, 2], [1, 2, 3]])
    np.testing.assert_array_equal(np.sort(out, axis=1), np.sort(f, axis=1))
    edges = [list(zip(row, np.roll(row, -1))) for row in out]
    assert ((1, 2) in edges[0]) != ((1, 2) in edges[1])


def test_orient_triangle_soup_rejects_topology_change():
    v = [[0., 0, 0], [1., 0, 0], [0., 1, 0], [0., -1, 0], [0., 0, 1]]
    with pytest.raises(RuntimeError, match="topology"):
        orient_triangle_soup(v, [[0, 1, 2], [1, 0, 3], [0, 1, 4]])


def test_orient_triangle_soup_empty_and_degenerate():
    assert orient_triangle_soup(np.eye(3), np.empty((0, 3), dtype=np.int32)).shape == (0, 3)
    with pytest.raises(ValueError, match="degenerate"):
        orient_triangle_soup(np.zeros((3, 3)), [[0, 1, 2]])
