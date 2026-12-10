"""已有六面体的有向面接合、原始编号和非法输入回归。"""

from itertools import product

import numpy as np
import pytest

from sindre_cgal.hexahedral_complex import get_hexahedral_incidence


LOCAL = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                  [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
FACETS = np.array([[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4],
                   [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]])


def hex_arrays(origins):
    rows = {}
    cells = []
    for origin in origins:
        cells.append([rows.setdefault(tuple(p), len(rows)) for p in LOCAL+origin])
    return np.array(list(rows), dtype=float), np.array(cells)


def verify_incidence(vertices, cells, result):
    faces, local, signs, owners, border = result
    assert all(a.dtype == np.int32 for a in result)
    assert faces.shape == (len(owners), 4) and owners.shape[1] == 2
    assert local.shape == signs.shape == (len(cells), 6)
    assert border.tolist() == np.flatnonzero(owners[:, 1] == -1).tolist()
    assert len({tuple(sorted(f)) for f in faces}) == len(faces)
    for c, row in enumerate(cells):
        orig = row[FACETS]
        for local_facet, fid in enumerate(local[c]):
            owner, neighbor = owners[fid]
            assert c in [owner, neighbor]
            sign = signs[c, local_facet]
            assert sign == (1 if c == owner else -1)
            a = faces[fid] if sign == 1 else faces[fid, ::-1]
            assert any(np.array_equal(orig[local_facet], np.roll(a, r)) for r in range(4))
            p, q, r = vertices[a[:3]]
            assert np.dot(vertices[row].mean(axis=0)-p, np.cross(q-p, r-p)) < 0


def test_cube_source_facet_and_boundary_orientation():
    result = get_hexahedral_incidence(LOCAL, [list(range(8))])
    verify_incidence(LOCAL, np.array([list(range(8))]), result)
    faces, local, signs, owners, border = result
    np.testing.assert_array_equal(faces, FACETS)
    assert local.tolist() == [list(range(6))]
    assert signs.tolist() == [[1]*6]
    assert owners.tolist() == [[0, -1]]*6
    assert border.tolist() == list(range(6))


def test_adjacent_pair_and_reordered_source_ids():
    vertices, cells = hex_arrays([(0, 0, 0), (1, 0, 0)])
    order = np.random.default_rng(110).permutation(len(vertices))
    ids = np.argsort(order)
    p, c = vertices[order], ids[cells[::-1]]
    result = get_hexahedral_incidence(p, c)
    verify_incidence(p, c, result)
    faces, local, signs, owners, border = result
    assert len(faces) == 11 and len(border) == 10
    internal = np.flatnonzero(owners[:, 1] != -1)
    assert internal.tolist() == [5] and owners[5].tolist() == [0, 1]
    assert local[1, 3] == 5 and signs[1, 3] == -1


def test_regular_grid_oracle_multiple_layers():
    size = (3, 4, 2)
    p, c = hex_arrays(product(*map(range, size)))
    p.setflags(write=False)
    c.setflags(write=False)
    result = get_hexahedral_incidence(p, c)
    verify_incidence(p, c, result)
    a, b, d = size
    boundary = 2*(a*b+a*d+b*d)
    internal = (a-1)*b*d+a*(b-1)*d+a*b*(d-1)
    assert len(result[0]) == boundary+internal
    assert len(result[-1]) == boundary and np.count_nonzero(result[2] == -1) == internal


def test_disconnected_separate_components_and_empty():
    p, c = hex_arrays([(0, 0, 0), (3, 0, 0)])
    verify_incidence(p, c, get_hexahedral_incidence(p, c))
    assert len(get_hexahedral_incidence(p, c)[-1]) == 12
    empty = get_hexahedral_incidence(np.empty((0, 3)), np.empty((0, 8), dtype=int))
    assert [x.shape for x in empty] == [(0, 4), (0, 6), (0, 6), (0, 2), (0,)]


@pytest.mark.parametrize("offset", [(1, 1, 0), (1, 1, 1)])
def test_edge_only_or_point_only_gluing_rejected(offset):
    p, c = hex_arrays([(0, 0, 0), offset])
    with pytest.raises(ValueError, match="stellar"):
        get_hexahedral_incidence(p, c)


def test_hand_inversion_nonplanarity_and_duplicate_cells():
    c = np.arange(8)[None]
    with pytest.raises(ValueError, match="outward"):
        get_hexahedral_incidence(LOCAL * [-1, 1, 1], c)
    p = LOCAL.astype(float)
    p[7, 2] = 1.2
    with pytest.raises(ValueError, match="planar"):
        get_hexahedral_incidence(p, c)
    with pytest.raises(ValueError, match="Duplicate"):
        get_hexahedral_incidence(LOCAL, np.vstack((c, c)))


def test_more_than_two_shared_facets_and_same_side_adjacency():
    p, c = hex_arrays([(0, 0, 0), (1, 0, 0)])
    extension = p[c[1, [1, 2, 5, 6]]] + [1, 0, 0]
    third = c[1].copy()
    third[[1, 2, 5, 6]] = np.arange(len(p), len(p)+4)
    with pytest.raises(ValueError, match="More than two"):
        get_hexahedral_incidence(np.vstack((p, extension)), np.vstack((c, third)))
    with pytest.raises(ValueError, match="opposite"):
        get_hexahedral_incidence(np.vstack((p, extension)), np.vstack((c[1], third)))


@pytest.mark.parametrize("cells", [[[0, 1, 2, 3]], [[0., 1., 2., 3., 4., 5., 6., 7.]],
                                  [[-1, 1, 2, 3, 4, 5, 6, 7]], [[0, 0, 2, 3, 4, 5, 6, 7]],
                                  [[0, 1, 2, 3, 4, 5, 6, 2**63]]])
def test_bad_indices(cells):
    with pytest.raises(ValueError):
        get_hexahedral_incidence(LOCAL, cells)


def test_unused_coordinate_and_coincident_source_id_rejected():
    with pytest.raises(ValueError, match="Unused"):
        get_hexahedral_incidence(np.vstack((LOCAL, [20, 2, 7])), [list(range(8))])
    with pytest.raises(ValueError, match="Coincident"):
        get_hexahedral_incidence(np.vstack((LOCAL, LOCAL[0])), [list(range(8))])


def test_cavity_and_non_axial_cell_adjacency():
    origins = [x for x in product(range(3), repeat=3) if x != (1, 1, 1)]
    p, c = hex_arrays(origins)
    p = p @ np.array([[2, 1, 0], [0, 3, 1], [1, 0, 4]])
    result = get_hexahedral_incidence(p, c)
    verify_incidence(p, c, result)
    assert len(result[-1]) == 60  # 54 个域外面与 6 个空腔面。
