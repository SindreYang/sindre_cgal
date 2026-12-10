from fractions import Fraction
from math import gcd
from math import lcm

import numpy as np
import pytest

from sindre_cgal.canonical_hyperplanes import get_hyperplane_keys


def exact_oracle(row, keep_sign):
    p = list(map(Fraction, map(float, row)))
    multiple = lcm(*(v.denominator for v in p))
    integers = [int(v * multiple) for v in p]
    common = gcd(*integers)
    if not keep_sign and next(v for v in integers if v) < 0:
        common = -common
    return [v // common for v in integers]


@pytest.mark.parametrize("dimension", [3, 4])
@pytest.mark.parametrize("oriented", [False, True])
def test_canonical_keys_match_big_integer_oracle(dimension, oriented):
    rng = np.random.default_rng(7)
    rows = np.ldexp(rng.integers(-4000, 4000, (128, dimension)).astype(float), rng.integers(-1000, 1000, (128, dimension)))
    keys = get_hyperplane_keys(rows, oriented=oriented)
    assert keys.dtype == object
    assert keys.tolist() == [exact_oracle(row, oriented) for row in rows]
    second = get_hyperplane_keys(np.ldexp(rows, 4), oriented=oriented)
    assert second.tolist() == keys.tolist()


def test_opposite_halfspaces_and_zero_offset():
    x = [[1, -2, 0], [-2, 4, 0], [0, 2, -4], [0, 1, -2]]
    assert get_hyperplane_keys(x).tolist() == [[1, -2, 0], [1, -2, 0], [0, 1, -2], [0, 1, -2]]
    assert get_hyperplane_keys(x, oriented=True).tolist()[1] == [-1, 2, 0]


def test_extreme_binary_exponents_and_one_ulp_difference():
    a = np.nextafter(0.0, 1.0)
    rows = [[a, 0, np.finfo(float).max], [a, 0, 1.0], [a, 0, np.nextafter(1.0, np.inf)]]
    v = get_hyperplane_keys(rows)
    assert v[0, 2].bit_length() > 2000
    assert v.tolist() == [exact_oracle(r, False) for r in rows]
    assert v[1].tolist() != v[2].tolist()


@pytest.mark.parametrize(
    "x,error", [([[0, 0, 1]], ValueError), ([[np.nan, 1, 0]], ValueError), ([[1, 2]], ValueError), ([[2**63 - 1, 1, 0]], ValueError), ([["1", "2", "3"]], TypeError)]
)
def test_invalid_inputs(x, error):
    with pytest.raises(error):
        get_hyperplane_keys(x)


def test_empty():
    assert get_hyperplane_keys(np.empty((0, 4))).shape == (0, 4)
