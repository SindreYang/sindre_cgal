"""用独立 Fraction 真值验证 CGAL 距离界限和精确容差。"""

from fractions import Fraction
from math import inf
from math import nextafter

import numpy as np
import pytest

from sindre_cgal.point_distance_bounds import compare_point_distances
from sindre_cgal.point_distance_bounds import get_point_distance_bounds


TINY = np.nextafter(0.0, 1.0)
MAX = np.finfo(np.float64).max


def _oracle(a, b):
    return sum((Fraction(float(x)) - Fraction(float(y))) ** 2 for x, y in zip(a, b))


def _verify(a, b):
    bounds = get_point_distance_bounds(a, b)
    assert bounds.shape == (len(a), 2)
    for x, y, (low, high) in zip(a, b, bounds):
        d2 = _oracle(x, y)
        assert 0.0 <= low <= high
        assert Fraction(float(low)) ** 2 <= d2
        if np.isfinite(high):
            assert d2 <= Fraction(float(high)) ** 2
        if low == high:
            assert Fraction(float(low)) ** 2 == d2
        else:
            assert nextafter(float(low), inf) == high
            assert Fraction(float(low)) ** 2 < d2
            if np.isfinite(high):
                assert d2 < Fraction(float(high)) ** 2


def test_exact_axis_pythagorean_and_no_motion():
    np.testing.assert_equal(get_point_distance_bounds([0, 0], [3, 4]), [5, 5])
    np.testing.assert_equal(get_point_distance_bounds([0, 0, 0], [1, 2, 2]), [3, 3])
    np.testing.assert_equal(get_point_distance_bounds([MAX, -MAX], [MAX, -MAX]), [0, 0])
    np.testing.assert_equal(get_point_distance_bounds([0, -TINY], [0, 0]), [TINY, TINY])


def test_adjacent_and_unrepresentable_true_distance():
    _verify(
        np.array([[0.0, 0.0], [1.0, TINY], [0.0, 0.0], [MAX, 0.0], [MAX, 2.0], [MAX, 1.0]]),
        np.array([[1.0, 1.0], [0.0, 0.0], [TINY, TINY], [-MAX, 0.0], [MAX, 1.0], [0.0, 0.0]]),
    )
    np.testing.assert_equal(get_point_distance_bounds([MAX, 0.0], [-MAX, 0.0]), [MAX, inf])
    np.testing.assert_equal(get_point_distance_bounds([1.0, TINY], [0.0, 0.0]), [1.0, np.nextafter(1.0, inf)])
    np.testing.assert_equal(get_point_distance_bounds([MAX, TINY], [0.0, 0.0]), [MAX, inf])


@pytest.mark.parametrize("dim", [2, 3])
def test_dense_fraction_oracle_randomized_ieee_representations(dim):
    rng = np.random.default_rng(28219)
    # 从全部二进制指数采样，覆盖次正规数、极大异号和跨量级坐标。
    a = rng.integers(0, np.iinfo(np.uint64).max, (1600, dim), dtype=np.uint64).view(np.float64)
    b = rng.integers(0, np.iinfo(np.uint64).max, (1600, dim), dtype=np.uint64).view(np.float64)
    rows = np.isfinite(a).all(axis=1) & np.isfinite(b).all(axis=1)
    _verify(a[rows], b[rows])


def test_exact_tolerance_handles_same_rounded_distance():
    actual = compare_point_distances([[0.0, 0.0], [0.0, 0.0], [0.0, 0.0]], [[3.0, 4.0], [5.0, TINY], [4.0, 0.0]], 5.0)
    assert actual.dtype == np.int8
    np.testing.assert_equal(actual, [0, 1, -1])
    assert compare_point_distances([MAX, 0.0], [-MAX, 0.0], MAX) == 1
    assert compare_point_distances([MAX, 0.0], [0.0, 0.0], MAX) == 0


def test_threshold_fraction_oracle():
    rng = np.random.default_rng(1381)
    a = rng.normal(size=(200, 3))
    b = rng.normal(size=(200, 3))
    r = np.linalg.norm(a - b, axis=1)  # 最难分支：容差就在舍入后的近似值。
    truth = [(q > 0) - (q < 0) for q in (_oracle(x, y) - Fraction(float(s)) ** 2 for x, y, s in zip(a, b, r))]
    np.testing.assert_equal(compare_point_distances(a, b, r), truth)


def test_batch_axis_and_empty():
    a = np.zeros((2, 3, 3))
    assert get_point_distance_bounds(a, a).shape == (2, 3, 2)
    assert compare_point_distances(a, a, np.zeros((2, 3))).shape == (2, 3)
    e = np.empty((0, 2))
    assert get_point_distance_bounds(e, e).shape == (0, 2)
    assert compare_point_distances(e, e, np.empty((0,))).shape == (0,)
    assert compare_point_distances(e, e, 0.0).shape == (0,)


@pytest.mark.parametrize(
    ("a", "b"),
    [
        ([], []),
        ([1.0, 2.0], [1.0, 2.0, 3.0]),
        (1.0, 1.0),
        ([0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0]),
        ([np.nan, 0.0], [0.0, 0.0]),
        ([np.inf, 0.0], [0.0, 0.0]),
    ],
)
def test_rejects_invalid_points(a, b):
    with pytest.raises(ValueError):
        get_point_distance_bounds(a, b)
    with pytest.raises(ValueError):
        compare_point_distances(a, b, 1.0)


@pytest.mark.parametrize("r", [-1.0, np.inf, np.nan, [0.0], []])
def test_rejects_invalid_radius(r):
    with pytest.raises(ValueError):
        compare_point_distances([0.0, 0.0], [1.0, 0.0], r)
