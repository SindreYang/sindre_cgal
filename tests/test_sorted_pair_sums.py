from fractions import Fraction

import numpy as np
import pytest

from sindre_cgal.sorted_pair_sums import get_pair_sum_lower_bound


@pytest.mark.parametrize(
    "left,right,bound",
    [
        ([-5, -2, 1], [0, 2, 9], -3),
        ([0, 2, 2, 7], [-1, 0, 0, 3, 8], 2),
        ([1], [1, 4, 5, 9, 10], 9),
        (np.arange(29), [10], 23),
        ([-3, -2, -2], [1, 1, 1], -50),
        ([1], [1], 2),
        ([1], [-2], 0),
        ([], [1], 0),
        ([1], [], 0),
        ([1e16], [0, 1, 2], 1e16),
        ([1e16], [0, 1, 2], np.nextafter(1e16, np.inf)),
        ([-1e200, 0], [0, 1e200], 0),
    ],
)
def test_pairs_match_exact_brute_force(left, right, bound):
    expected = min(
        (
            (Fraction(float(a)) + Fraction(float(b)), i, j)
            for i, a in enumerate(left)
            for j, b in enumerate(right)
            if Fraction(float(a)) + Fraction(float(b)) >= Fraction(float(bound))
        ),
        default=None,
    )
    actual = get_pair_sum_lower_bound(left, right, bound)
    assert actual == (None if expected is None else (float(expected[0]), expected[1], expected[2]))


def test_random_rectangular_matrices():
    rng = np.random.default_rng(3)
    for n, m in [(3, 100), (8, 32), (73, 15), (2, 2), (30, 73)]:
        for bound in rng.integers(-100, 100, 10):
            a = np.sort(rng.integers(-100, 100, n))
            b = np.sort(rng.integers(-100, 100, m))
            oracle = min(((int(x + y), i, j) for i, x in enumerate(a) for j, y in enumerate(b) if x + y >= bound), default=None)
            assert get_pair_sum_lower_bound(a, b, bound) == oracle


@pytest.mark.parametrize(
    "left,right,bound",
    [
        ([1, 0], [1], 0),
        ([1], [3, 2], 0),
        ([np.inf], [1], 0),
        ([0], [1], np.inf),
        ([[1]], [1], 0),
    ],
)
def test_invalid_axes(left, right, bound):
    with pytest.raises(ValueError):
        get_pair_sum_lower_bound(left, right, bound)


def test_result_overflow_distinct_from_missing():
    high = np.finfo(float).max
    with pytest.raises(OverflowError):
        get_pair_sum_lower_bound([high], [high], 0)
    assert get_pair_sum_lower_bound([-high], [-high], 0) is None
