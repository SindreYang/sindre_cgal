"""显式边界缝合：原行映射、相邻关系和选区隔离。"""

import numpy as np
import pytest

from sindre_cgal.repair import stitch_mesh_border_pairs


def two_seams():
    seam = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0],
                     [1, 0, 0], [0, 0, 0], [1, -1, 0]], dtype=float)
    return np.concatenate((seam, seam + [4, 0, 0])), np.arange(12).reshape(4, 3)


def test_only_selected_seam_is_stitched():
    vertices, faces = two_seams()
    original = vertices.copy(), faces.copy()
    out_v, out_f, count = stitch_mesh_border_pairs(vertices, faces, [[[1, 0], [4, 3]]])
    assert count == 1 and len(out_v) == 10 and len(out_f) == 4
    np.testing.assert_array_equal(vertices, original[0])
    np.testing.assert_array_equal(faces, original[1])
    for i in range(4):
        actual = out_v[out_f[i]]
        assert any(np.array_equal(np.roll(actual, j, axis=0), vertices[faces[i]]) for j in range(3))
    assert len(set(out_f[0]) & set(out_f[1])) == 2
    assert not set(out_f[2]) & set(out_f[3])


def test_empty_stitch_preserves_valid_mesh():
    vertices, faces = two_seams()
    out_v, out_f, count = stitch_mesh_border_pairs(vertices, faces, np.empty((0, 2, 2), dtype=int))
    np.testing.assert_array_equal(out_v, vertices)
    np.testing.assert_array_equal(out_f, faces)
    assert count == 0


@pytest.mark.parametrize("pairs,match", [
    ([[[0, 1], [4, 3]]], "directed border"),
    ([[[1, 0], [10, 9]]], "exactly"),
    ([[[1, 0], [4, 3]], [[1, 0], [10, 9]]], "disjoint"),
    ([[[1, 0], [4, 65535]]], "out of bounds"),
])
def test_unsafe_pair_contract_is_rejected(pairs, match):
    vertices, faces = two_seams()
    with pytest.raises(ValueError, match=match):
        stitch_mesh_border_pairs(vertices, faces, pairs)
