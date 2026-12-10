import numpy as np
import pytest

from compas_cgal.polyhedral_facet_split import split_polyhedral_facet


def pack(faces):
    sizes = np.array([len(face) for face in faces])
    return np.r_[0, np.cumsum(sizes)], np.concatenate(faces)


def unpack(offsets, corners):
    return [corners[a:b].tolist() for a, b in zip(offsets[:-1], offsets[1:])]


def cube():
    v = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], dtype=float)
    f = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]
    return v, f


def test_cube_preserves_untouched_face_rows_and_orientation():
    v, f = cube()
    offsets, indices = pack(f)
    old_v, old_i = v.copy(), indices.copy()
    o, r, src = split_polyhedral_facet(v, offsets, indices, 1, 4, 6)
    split = unpack(o, r)
    assert len(split) == 7 and len(split[1]) == len(split[-1]) == 3
    assert set(split[1]) & set(split[-1]) == {4, 6}
    for ix in [0, 2, 3, 4, 5]:
        assert split[ix] == f[ix]
    np.testing.assert_array_equal(src, [0, 1, 2, 3, 4, 5, 1])
    for row in [split[1], split[-1]]:
        a, b, c = v[row]
        assert np.cross(b - a, c - a)[2] > 0
    np.testing.assert_array_equal(v, old_v)
    np.testing.assert_array_equal(indices, old_i)


def test_valid_open_pentagon_split_into_triangle_and_quad():
    v = np.array([[0, 0, 0], [2, 0, 0], [3, 1, 0], [1.5, 3, 0], [-1, 1, 0]])
    o, r, source = split_polyhedral_facet(v, [0, 5], list(range(5)), 0, 0, 2)
    f = unpack(o, r)
    assert sorted(map(len, f)) == [3, 4]
    assert set(f[0]) & set(f[1]) == {0, 2}
    np.testing.assert_array_equal(source, [0, 0])


@pytest.mark.parametrize("a,b", [(4, 5), (4, 4), (4, 0), (4, 8), (-1, 6)])
def test_non_diagonal_or_unknown_endpoint(a, b):
    v, f = cube()
    with pytest.raises(ValueError):
        split_polyhedral_facet(v, *pack(f), 1, a, b)


def test_reject_bent_or_concave_facet():
    for v in [np.array([[0.0, 0, 0], [1, 0, 0], [1, 1, 0.1], [0, 1, 0]]), np.array([[0.0, 0, 0], [2, 0, 0], [0.5, 0.5, 0], [0, 2, 0]])]:
        with pytest.raises(ValueError):
            split_polyhedral_facet(v, [0, 4], [0, 1, 2, 3], 0, 0, 2)


def test_bad_face_arrays():
    v, f = cube()
    for offsets, corners in [([0, 4], [0, 1, 2]), ([0, 4], [0, 1, 1, 3]), ([0, 4], [0, 1, 2, -3]), ([0, 4], [0.0, 1, 2, 3])]:
        with pytest.raises(ValueError):
            split_polyhedral_facet(v, offsets, corners, 0, 0, 2)
