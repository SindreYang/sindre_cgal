from fractions import Fraction

import numpy as np
import pytest

from sindre_cgal.polynomial_algorithms import get_polynomial_gcd
from sindre_cgal.polynomial_algorithms import get_polynomial_resultant
from sindre_cgal.polynomial_algorithms import square_free_decompose


def poly(*factors):
    result = np.array([1], dtype=object)
    for a in factors:
        result = np.convolve(result, np.asarray(a, dtype=object))
    return result


def test_gcd_cgal_example_and_order_independence():
    # CGAL Polynomial/gcd_up_to_constant_factor.cpp：共同首一因子 x²-2。
    f = np.array([210, -42, -105, 21])
    g = np.array([84, -28, -42, 14])
    result = get_polynomial_gcd(f, g)
    assert result.tolist() == [Fraction(-2), Fraction(0), Fraction(1)]
    np.testing.assert_array_equal(get_polynomial_gcd(g, f), result)
    assert result.dtype == object


def test_gcd_returns_exact_non_binary_fractions():
    a = [1, 3]
    b = poly(a, [2, 7]).astype(np.int64)
    assert get_polynomial_gcd(a, b).tolist() == [Fraction(1, 3), Fraction(1)]
    assert get_polynomial_gcd([0, 0], [-13, -9, 0]).tolist() == [Fraction(13, 9), Fraction(1)]
    assert get_polynomial_gcd([0, 0], [0]).tolist() == [Fraction(0)]
    assert get_polynomial_gcd([42], [1, 7, 8]).tolist() == [Fraction(1)]


def test_int64_and_uint64_are_not_rounded_to_float():
    positive = 2**64 - 1
    negative = -(2**63) + 3
    a = np.array([positive, 1], dtype=np.uint64)
    b = np.array([negative, 1], dtype=np.int64)
    assert get_polynomial_gcd(a, [0]).tolist() == [Fraction(positive), Fraction(1)]
    assert get_polynomial_gcd(b, [0]).tolist() == [Fraction(negative), Fraction(1)]


def test_float_binary_contract_and_extreme_output():
    assert get_polynomial_gcd([-0.1, 0.3], [0])[0] == Fraction(-0.1) / Fraction(0.3)
    c = np.array([0.375, -0.625], dtype=np.float32)
    assert get_polynomial_gcd(c, np.array([0], dtype=np.uint8))[0] == Fraction(-3, 5)
    tiny = np.nextafter(0.0, 1.0)
    assert get_polynomial_gcd([1.0, tiny], [0])[0] == 2**1074


def test_square_free_groups_all_repeated_factors_and_reconstructs():
    q = [1, 0, 1]
    r = [-2, 1]
    s = [1, 1]
    actual = (-12 * poly(q, q, r, r, s, s, s)).astype(np.int64)
    leading, factors, ranks = square_free_decompose(actual)
    assert leading == Fraction(-12)
    np.testing.assert_array_equal(ranks, [2, 3])
    np.testing.assert_array_equal(factors[0], poly(q, r))
    np.testing.assert_array_equal(factors[1], s)
    rebuilt = leading * poly(*(f for f, m in zip(factors, ranks) for _ in range(m)))
    np.testing.assert_array_equal(rebuilt, actual)
    assert ranks.dtype == np.int32
    assert all(all(isinstance(x, Fraction) for x in f) for f in factors)


def test_square_free_has_nonreal_irreducible_factor_and_rational_leading():
    leading, factors, ranks = square_free_decompose([0.125, 0, 0.25, 0, 0.125])
    assert leading == Fraction(1, 8) and ranks.tolist() == [2]
    assert factors[0].tolist() == [1, 0, 1]
    leading, factors, ranks = square_free_decompose(poly([1, 3], [1, 3], [1, 3], [1, 3]).astype(np.int64))
    assert leading == 81
    assert factors[0].tolist() == [Fraction(1, 3), 1] and ranks.tolist() == [4]


def test_constants_zero_and_accepted_degree_cap():
    leading, factors, ranks = square_free_decompose([-13, 0, 0])
    assert leading == Fraction(-13) and factors == [] and ranks.shape == (0,)
    with pytest.raises(ValueError, match="zero"):
        square_free_decompose([0, 0])
    p = np.zeros(259, dtype=np.int64)
    p[256] = 1
    leading, factors, ranks = square_free_decompose(p)
    assert leading == 1 and factors[0].tolist() == [0, 1] and ranks.tolist() == [256]
    p[257] = 1
    with pytest.raises(ValueError, match="degree"):
        square_free_decompose(p)


@pytest.mark.parametrize("bad", [[], [[0, 1]], [1, np.inf], [np.nan], ["1", "2"], [1 + 0j, 2]])
def test_invalid_inputs(bad):
    with pytest.raises(ValueError):
        square_free_decompose(bad)
    with pytest.raises(ValueError):
        get_polynomial_gcd([1], bad)


def test_strided_and_readonly_numpy_inputs():
    base = np.array([1, 999, 3, 999])
    view = base[::2]
    view.flags.writeable = False
    assert get_polynomial_gcd(view, [0]).tolist() == [Fraction(1, 3), 1]
    assert base.tolist() == [1, 999, 3, 999]


def test_unaligned_integer_buffers_are_copied_before_native_read():
    storage = bytearray(17)
    unaligned = np.ndarray(2, dtype=np.int64, buffer=storage, offset=1)
    unaligned[:] = [7, 11]
    assert not unaligned.flags.aligned
    assert get_polynomial_gcd([0], unaligned).tolist() == [Fraction(7, 11), 1]

def test_resultant_exact_order_and_common_root():
    assert get_polynomial_resultant([0.25, 0.5], [1, 1]) == Fraction(1, 4)
    assert get_polynomial_resultant([1, 1], [0.25, 0.5]) == Fraction(-1, 4)
    assert get_polynomial_resultant([1, -2, 1], [-1, 1]) == 0
    assert get_polynomial_resultant([1, 0, 1], [-2, 1]) == 5
    top = np.array([2**64 - 1, 1], dtype=np.uint64)
    assert get_polynomial_resultant(top, [0, 1]) == Fraction(-(2**64 - 1))


def test_resultant_boundary_conditions():
    assert get_polynomial_resultant([0], [0]) == 0
    assert get_polynomial_resultant([2], [0, 0]) == 0
    assert get_polynomial_resultant([-2, 0], [3, 0]) == 1
    assert get_polynomial_resultant([-2], [1, 2, 3, 0]) == 4
    assert get_polynomial_resultant([1, 2, 3, 0], [-2]) == 4
    with pytest.raises(ValueError, match="finite"):
        get_polynomial_resultant([np.nan], [0])
    with pytest.raises(ValueError, match="degree"):
        get_polynomial_resultant([1], [1] * 258)
