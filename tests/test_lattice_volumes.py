from itertools import permutations

import numpy as np
import pytest

from compas_cgal.lattice_volumes import get_lattice_simplex_volumes


def determinant(x):
    d = x.shape[-1]
    m = [[int(x[i + 1, j]) - int(x[0, j]) for j in range(d)] for i in range(d)]
    result = 0
    for w in permutations(range(d)):
        order = sum(w[i] > w[j] for i in range(d) for j in range(i + 1, d))
        term = (-1) ** order
        for i, col in enumerate(w):
            term *= m[i][col]
        result += term
    return result


@pytest.mark.parametrize("d", [2, 3])
def test_random_lattice_exact(d):
    rng = np.random.default_rng(491)
    x = rng.integers(-(2**63), (2**63) - 1, size=(5, 23, d + 1, d), dtype=np.int64)
    orig = x.copy()
    r = get_lattice_simplex_volumes(x)
    assert r.shape == (5, 23) and r.dtype == object
    assert all(type(value) is int for value in r.ravel())
    assert list(r.ravel()) == [determinant(s) for s in x.reshape(-1, d + 1, d)]
    np.testing.assert_array_equal(x, orig)


def test_exact_full_int64_range_and_winding():
    bottom, top = np.iinfo(np.int64).min, np.iinfo(np.int64).max
    v = np.full((4, 3), bottom, dtype=np.int64)
    for i in range(3):
        v[i + 1, i] = top
    x = np.stack((v, v[[0, 2, 1, 3]], v[[0, 1, 1, 3]]))
    exact = ((2**64) - 1) ** 3
    assert get_lattice_simplex_volumes(x).tolist() == [exact, -exact, 0]


def test_small_input_and_empty_batch():
    assert get_lattice_simplex_volumes([[0, 0], [1, 0], [0, 1]]).item() == 1
    assert get_lattice_simplex_volumes(np.empty((2, 0, 3, 2), dtype="int64")).shape == (2, 0)


@pytest.mark.parametrize("x,error", [
    (np.zeros((3, 2)), TypeError),
    (np.zeros((4, 2), dtype="int64"), ValueError),
    (np.full((3, 2), 2**63, dtype="uint64"), ValueError),
])
def test_bad_input(x, error):
    with pytest.raises(error):
        get_lattice_simplex_volumes(x)
