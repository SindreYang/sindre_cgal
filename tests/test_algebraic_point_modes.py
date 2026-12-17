from fractions import Fraction

import pytest

from sindre_cgal.algebraic_roots import (
    AlgebraicPoint2, AlgebraicRoot, get_real_root_count, solve_algebraic_points,
)


def test_root_construct_count_and_exact_shared_root():
    p = [-2, 0, 1]
    assert get_real_root_count(p) == 2
    assert get_real_root_count([4, 0, -4, 0, 1]) == 2
    assert get_real_root_count([4]) == 0
    with pytest.raises(ValueError):
        get_real_root_count([0])
    positive = AlgebraicRoot.from_index(p, 1)
    assert positive.compare(AlgebraicRoot.from_interval(p, 0, 2)) == 0
    assert positive.compare(AlgebraicRoot.from_index([4, 0, -4, 0, 1], 1)) == 0
    assert AlgebraicRoot.from_index(p, 0).compare(positive) == -1
    with pytest.raises((ValueError, IndexError)):
        AlgebraicRoot.from_index(p, 3)
    with pytest.raises(ValueError, match="isolate"):
        AlgebraicRoot.from_interval(p, -2, 2)


def test_root_index_uses_distinct_roots_of_a_repeated_factor():
    polynomial = [16, -32, 24, -8, 1]  # (x - 2)^4
    assert get_real_root_count(polynomial) == 1
    assert AlgebraicRoot.from_index(polynomial, 0).get_approximation() == (2, 2)
    with pytest.raises((ValueError, IndexError)):
        AlgebraicRoot.from_index(polynomial, 1)
    with pytest.raises((ValueError, IndexError)):
        AlgebraicRoot.from_index([1, 0, 1], 0)


def test_guaranteed_precision_and_separating_rational():
    root = AlgebraicRoot.from_index([-2, 0, 1], 1)
    other = AlgebraicRoot.from_index([-Fraction(141, 100), 1], 0)
    bound = root.isolate_against([-Fraction(141, 100), 1])
    assert bound[0] > Fraction(141, 100)
    sep = other.get_rational_between(root)
    assert Fraction(141, 100) < sep and sep*sep < 2
    for relative in (False, True):
        lo, hi = root.get_approximation(85, relative=relative)
        assert lo*lo < 2 < hi*hi
        gap = hi-lo if not relative else (hi-lo)/min(abs(lo), abs(hi))
        assert gap <= Fraction(1, 2**85)
    with pytest.raises(ValueError, match="increasing"):
        root.get_rational_between(other)


def test_sign_zeros_and_precision_for_large_exact_input():
    x = 2**56 + 3
    root = AlgebraicRoot.from_index([-x, 1], 0)
    assert root.get_approximation() == (x, x)
    assert root.is_zero_at([-x, 1])
    assert root.sign_at([-(x+1), 1]) == -1
    assert root.sign_at([-(x-1), 1]) == 1
    assert root.sign_at([0]) == 0
    a, b = root.get_polynomial()
    assert a+b*x == 0


def test_finite_system_native_coordinates_and_sign():
    circle = {(2,0): 1, (0,2): 1, (0,0): -1}
    diagonal = {(1,0): 1, (0,1): -1}
    rows = solve_algebraic_points(circle, diagonal)
    assert len(rows) == 2
    neg, pos = (p for p, _ in rows)
    assert neg.compare(pos) == -1
    for p in (neg, pos):
        assert p.is_zero_at(circle) and p.is_zero_at(diagonal)
        assert p.get_coordinate(0).compare(p.get_coordinate(1)) == 0
        assert p.get_coordinate(0).is_zero_at([-1, 0, 2])
        xy = p.get_approximation(70)
        assert all(hi-lo <= Fraction(1, 2**70) for lo, hi in xy)
    assert pos.sign_at({(1,0): 1}) == 1
    assert neg.sign_at({(1,0): 1}) == -1
    with pytest.raises(ValueError, match="finite"):
        solve_algebraic_points(diagonal, diagonal)
    assert solve_algebraic_points(circle, {(0,0): 2}) == []


def test_independent_coordinate_constructor_and_polynomials():
    x = AlgebraicRoot.from_index([-2, 0, 1], 1)
    y = AlgebraicRoot.from_index([-3, 0, 1], 0)
    p = AlgebraicPoint2.from_coordinates(x, y)
    assert p.get_coordinate(0).compare(x) == 0
    assert p.get_coordinate(1).compare(y) == 0
    assert x.is_zero_at(p.get_coordinate_polynomial(0))
    assert y.is_zero_at(p.get_coordinate_polynomial(1))
    assert p.is_zero_at({(2,0): 1, (0,2): 1, (0,0): -5})
