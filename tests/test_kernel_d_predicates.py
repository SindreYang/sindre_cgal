"""高维精确谓词的解析解与有理数真值回归。"""

from fractions import Fraction

import numpy as np
import pytest

from sindre_cgal.kernel_d_predicates import compare_squared_distances
from sindre_cgal.kernel_d_predicates import get_affine_rank
from sindre_cgal.kernel_d_predicates import get_circumsphere_side
from sindre_cgal.kernel_d_predicates import get_simplex_orientation
from sindre_cgal.kernel_d_predicates import is_in_simplex


def rank_pivots(rows):
    m = [[Fraction(int(v)) for v in row] for row in rows]
    pivots, pivot_row = [], 0
    for j in range(len(m[0])):
        candidates = [i for i in range(pivot_row, len(m)) if m[i][j]]
        if not candidates:
            continue
        i = candidates[0]
        m[pivot_row], m[i] = m[i], m[pivot_row]
        p = m[pivot_row][j]
        pivots.append((p, i != pivot_row))
        for k in range(pivot_row + 1, len(m)):
            ratio = m[k][j]/p
            for x in range(j, len(m[k])):
                m[k][x] -= ratio*m[pivot_row][x]
        pivot_row += 1
    return pivots


def reference_orientation(simplex):
    p = rank_pivots(simplex[1:]-simplex[0])
    if len(p) < simplex.shape[1]:
        return 0
    negative = sum(int(value < 0) + int(swapped) for value, swapped in p)
    return -1 if negative % 2 else 1


@pytest.mark.parametrize("dim", [4, 5, 8])
def test_orientation_rational_oracle(dim):
    rng = np.random.default_rng(71 + dim)
    s = rng.integers(-3, 4, size=(4, 3, dim+1, dim))
    # 故意制造仿射依赖；其余方向由 Fraction 高斯消元独立核对。
    s[1, 2, -1] = s[1, 2, 0]
    expected = np.array([reference_orientation(x) for x in s.reshape(-1, dim+1, dim)]).reshape(4, 3)
    actual = get_simplex_orientation(s)
    assert actual.dtype == np.int32 and actual.shape == (4, 3)
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize("dim", [4, 9, 33])
def test_simplex_orientation_extreme_scale(dim):
    basis = np.vstack((np.zeros((1, dim)), np.eye(dim)))
    reverse = basis.copy()
    reverse[[1, 2]] = reverse[[2, 1]]
    tiny = np.nextafter(0., 1.)
    huge = np.finfo(float).max
    batches = np.stack((basis*tiny, reverse*huge, np.zeros_like(basis)))
    assert get_simplex_orientation(batches).tolist() == [1, -1, 0]


def test_rank_empty_embedded_and_exact_small_independent_direction():
    p = np.array([
        [[1, 2, 0, 0], [1, 3, 0, 0], [1, 4, 0, 0], [1, 1, 0, 0]],
        [[1, 2, 0, 0], [1, 3, 0, 0], [1, 4, 0, 1e-300], [1, 1, 0, 0]],
        [[1, 2, 0, 0], [1, 2, 0, 0], [1, 2, 0, 0], [1, 2, 0, 0]],
    ])
    assert get_affine_rank(p).tolist() == [1, 2, 0]
    assert get_affine_rank(np.empty((2, 0, 5))).tolist() == [-1, -1]
    assert get_affine_rank(np.ones((1, 6))).item() == 0
    assert get_affine_rank(np.empty((0, 4, 5))).shape == (0,)


@pytest.mark.parametrize("dim", [4, 6, 11])
def test_affine_rank_rational_oracle(dim):
    rng = np.random.default_rng(21)
    p = rng.integers(-50, 51, size=(14, 7, min(dim, 4)))
    p = np.pad(p, ((0, 0), (0, 0), (0, dim-p.shape[-1])))
    out = get_affine_rank(p)
    assert out.tolist() == [len(rank_pivots(b[1:]-b[0])) for b in p]


def test_embedded_closed_simplex():
    triangle = np.array([[0, 0, 2, 0, 0], [1, 0, 2, 0, 0], [0, 1, 2, 0, 0]])
    q = np.array([
        [0.25, 0.25, 2, 0, 0], [0, 0, 2, 0, 0], [0.5, 0.5, 2, 0, 0],
        [1, 1, 2, 0, 0], [0.25, 0.25, 2, 1e-300, 0],
    ])
    assert is_in_simplex(np.broadcast_to(triangle, (5, 3, 5)), q).tolist() == [True, True, True, False, False]
    assert is_in_simplex(triangle[:1], triangle[0]).item()
    assert not is_in_simplex(triangle[:1], triangle[1]).item()


@pytest.mark.parametrize("dim", [4, 5, 7])
def test_circumsphere_classification_independent_of_winding(dim):
    simplex = np.vstack((np.zeros((1, dim)), np.eye(dim)))
    batch = np.stack((simplex, simplex[::-1], simplex, simplex[::-1]))
    query = np.stack((np.full(dim, 0.5), np.ones(dim), np.full(dim, 2.), np.zeros(dim)))
    assert get_circumsphere_side(batch, query).tolist() == [1, 0, -1, 0]


def test_exact_distance_ordering_when_squared_distance_outside_f64_range():
    huge = np.finfo(float).max
    tiny = np.nextafter(0., 1.)
    a = np.zeros((2, 2, 4))
    b = np.array([[[huge, huge, 0, 0], [tiny, 0, 0, 0]], [[0, huge, 0, 0], [-huge, 0, 0, 0]]])
    c = np.array([[[huge, 0, 0, 0], [tiny, tiny, 0, 0]], [[huge, 0, 0, 0], [huge, 0, 0, 0]]])
    assert compare_squared_distances(a, b, c).tolist() == [[1, -1], [0, 0]]
    assert compare_squared_distances(a[0, 0], b[0, 0], c[0, 0]).item() == 1


def test_invalid_and_empty_batches():
    with pytest.raises(ValueError):
        get_affine_rank(np.ones((3, 3)))
    with pytest.raises(ValueError):
        get_simplex_orientation(np.ones((4, 4)))
    with pytest.raises(ValueError, match="Affinely dependent"):
        is_in_simplex(np.ones((4, 4)), np.ones(4))
    with pytest.raises(ValueError, match="Affinely dependent"):
        get_circumsphere_side(np.zeros((5, 4)), np.ones(4))
    with pytest.raises(ValueError):
        compare_squared_distances(np.zeros(4), np.zeros(4), np.full(4, np.nan))
    assert get_simplex_orientation(np.empty((0, 5, 4))).shape == (0,)
    assert is_in_simplex(np.empty((0, 5, 4)), np.empty((0, 4))).shape == (0,)
