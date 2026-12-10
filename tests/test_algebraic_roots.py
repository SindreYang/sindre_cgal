"""CGAL 代数实根的重数、精确顺序和 float64 向外包围回归。"""

from fractions import Fraction

import numpy as np
import pytest

from compas_cgal.algebraic_roots import get_real_root_intervals


def multiply_factors(*factors):
    p = [1]
    for factor in factors:
        p = np.polynomial.polynomial.polymul(p, factor)
    return p


def test_repeated_real_irrational_and_complex_factors():
    p = multiply_factors([2, 1], [2, 1], [2, 1], [-1, 1], [-1, 1], [-2, 0, 1], [1, 0, 1])
    bounds, counts = get_real_root_intervals(np.r_[p, 0, 0])
    assert bounds.dtype == np.float64 and counts.dtype == np.int32
    assert counts.tolist() == [3, 1, 2, 1]
    np.testing.assert_array_equal(bounds[[0, 2]], [[-2., -2.], [1., 1.]])
    for j, side in ((1, -1), (3, 1)):
        a, b = bounds[j]
        assert np.nextafter(a, np.inf) == b
        assert (Fraction(a)**2 - 2) * side < 0
        assert (Fraction(b)**2 - 2) * side > 0


def test_exact_rational_rounding_and_repeated_irrational_multiplicity():
    bounds, counts = get_real_root_intervals([-1, 3])
    a, b = bounds[0]
    assert counts.tolist() == [1] and Fraction(a) < Fraction(1, 3) < Fraction(b)
    assert np.nextafter(a, np.inf) == b

    p = multiply_factors([-2, 0, 1], [-2, 0, 1], [-2, 0, 1])
    r, counts = get_real_root_intervals(p)
    assert counts.tolist() == [3, 3]
    assert r[0, 0] == -r[1, 1] and r[0, 1] == -r[1, 0]


def test_underflow_float_enclosures_may_touch_but_roots_are_not_merged():
    δ = np.nextafter(0., 1.)
    bounds, counts = get_real_root_intervals([0, δ, 2])
    assert counts.tolist() == [1, 1]
    np.testing.assert_array_equal(bounds, [[-δ, 0], [0, 0]])
    assert Fraction(bounds[0, 0]) < -Fraction(δ)/2 < Fraction(bounds[0, 1])


def test_out_of_float_range_has_unbounded_endpoint():
    δ = np.nextafter(0., 1.)
    H = np.finfo(float).max
    for c, expected in [([-1, δ], [H, np.inf]), ([1, δ], [-np.inf, -H])]:
        r, m = get_real_root_intervals(c)
        assert m.tolist() == [1]
        np.testing.assert_array_equal(r[0], expected)


@pytest.mark.parametrize("scale", [np.nextafter(0., 1.), 1e-280, 1e280, np.finfo(float).max])
def test_float64_scale_preserves_roots(scale):
    r, m = get_real_root_intervals(np.array([-1., 0., 1.]) * scale)
    np.testing.assert_array_equal(r, [[-1., -1.], [1., 1.]])
    assert m.tolist() == [1, 1]


def test_separated_roots_represented_conservatively():
    # x^2 - x + 2^-52 附近的两个根分别逼近 0 与 1，验证确切包围。
    c = 2.**-52
    bounds, multiplicities = get_real_root_intervals([c, -1, 1])
    assert multiplicities.tolist() == [1, 1]
    for i, (a, b) in enumerate(bounds):
        assert np.nextafter(a, np.inf) == b
        def p(x):
            return Fraction(x)**2-Fraction(x)+Fraction(c)
        assert p(a)*p(b) < 0 and (p(a) > 0) == (i == 0)


def test_random_known_integer_multiplicities_and_sorted_output():
    rng = np.random.default_rng(71)
    for _ in range(18):
        roots = rng.choice(np.arange(-5, 6), size=5, replace=False)
        counts = rng.integers(1, 3, size=5)
        p = [1]
        for root, m in zip(roots, counts):
            p = multiply_factors(p, *([[-root, 1]]*m))
        r, m = get_real_root_intervals(p)
        order = np.argsort(roots)
        np.testing.assert_array_equal(r[:, 0], roots[order])
        np.testing.assert_array_equal(r[:, 1], roots[order])
        np.testing.assert_array_equal(m, counts[order])


@pytest.mark.parametrize("p", [[7], [7, 0], [1, 0, 1], [1, 0, 0, 0, 1]])
def test_no_real_roots(p):
    r, m = get_real_root_intervals(p)
    assert r.shape == (0, 2) and m.shape == (0,)


@pytest.mark.parametrize("p", [[], [0], [0, 0], [[1, 2]], [1, np.nan], [1, np.inf], [1]*258])
def test_invalid_polynomial(p):
    with pytest.raises(ValueError):
        get_real_root_intervals(p)


def test_distinct_huge_roots_can_share_one_float_enclosure():
    # Exact factors (x-2^1040)*(x-2^1041) after multiplying by 2^-1074.
    tiny = np.nextafter(0., 1.)
    maximum = np.finfo(float).max
    r, m = get_real_root_intervals([2.**1007, -3*2.**-34, tiny])
    assert m.tolist() == [1, 1]
    np.testing.assert_array_equal(r, [[maximum, np.inf], [maximum, np.inf]])
