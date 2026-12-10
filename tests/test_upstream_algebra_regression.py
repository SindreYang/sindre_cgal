"""Official CGAL 6.2.1 counterparts for the exposed algebra/optimizer contracts.

The cases use generated coefficients and independent exact or analytic witnesses;
the wrapper does not expose CGAL's general multivariate algebra or QP parser.
"""

from fractions import Fraction

import numpy as np
import pytest

from sindre_cgal.algebraic_roots import get_real_root_intervals
from sindre_cgal.halfspace_projection import project_points_to_halfspaces as project
from sindre_cgal.polynomial_algorithms import get_polynomial_gcd
from sindre_cgal.polynomial_algorithms import square_free_decompose


def _product(*factors):
    out = np.array([Fraction(1)], dtype=object)
    for factors_i in factors:
        out = np.convolve(out, np.asarray(factors_i, dtype=object))
    return out


def _differentiate(coefficients):
    return [i * coefficients[i] for i in range(1, len(coefficients))]


def _integral(coefficients):
    assert all(Fraction(value).denominator == 1 for value in coefficients)
    return np.array([int(value) for value in coefficients], dtype=np.int64)


def _divide_exact(numerator, denominator):
    """Independent rational long division, used only for the test oracle."""
    left = list(map(Fraction, numerator))
    right = list(map(Fraction, denominator))
    quotient = [Fraction(0)] * (len(left) - len(right) + 1)
    for offset in reversed(range(len(quotient))):
        value = left[offset + len(right) - 1] / right[-1]
        quotient[offset] = value
        for j, divisor_coefficient in enumerate(right):
            left[offset + j] -= value * divisor_coefficient
    assert not any(left)
    return quotient


def test_polynomial_repeated_mixed_factors_agree_across_independent_operations():
    # Polynomial/test/Polynomial/polynomial_gcd.cpp compares gcd modulo
    # normalization; instantiate a primitive, non-monic product with repeated
    # irreducibles. Check f/g divisibility independently, not via native calls.
    a = [3, 2]
    b = [1, 1, 5]
    c = [-7, 1]
    f = _integral(-6 * _product(a, a, a, b, b, c))
    leading, factors, ranks = square_free_decompose(f)
    expected = ([Fraction(1, 5), Fraction(1, 5), Fraction(1)], [Fraction(3, 2), Fraction(1)])
    assert leading == -1200
    assert ranks.tolist() == [1, 2, 3]
    assert [factor.tolist() for factor in factors] == [c, *expected]
    repeated = _product(expected[0], expected[1], expected[1]).tolist()
    result = get_polynomial_gcd(f, _integral(_differentiate(f)))
    assert result.tolist() == repeated
    for inputs in [f, _differentiate(f)]:
        Q = _divide_exact(inputs, result)
        assert _product(result, Q).tolist() == list(inputs)
    rebuilt = leading * _product(*(factor for factor, rank in zip(factors, ranks) for _ in range(rank)))
    np.testing.assert_array_equal(rebuilt, f)


@pytest.mark.parametrize("magnitude", [63, 127])
def test_sparse_high_degree_polynomials_preserve_exact_cofactor_semantics(magnitude):
    # Polynomial/test/Polynomial/include/CGAL/gen_sparse_polynomial.h
    # exercises sparse polynomials. The wrapper input is dense; holes in the
    # coefficients and a forced rational monic cofactor stress both semantics.
    c = [5, 0, 0, 0, 0, 3]
    f = _integral(_product(c, [-2] + [0] * (magnitude - 1) + [1]))
    g = _integral(_product(c, [3, 1]))
    expected = [Fraction(5, 3), 0, 0, 0, 0, 1]
    ab = get_polynomial_gcd(f, g)
    ba = get_polynomial_gcd(g, f)
    assert ab.tolist() == ba.tolist() == expected
    assert len(_divide_exact(f, ab)) == magnitude + 1
    assert _divide_exact(g, ab) == [Fraction(9), Fraction(3)]


def test_root_isolation_separates_near_repeated_rational_roots():
    # Algebraic_kernel_d/test/Algebraic_kernel_d/Algebraic_real_d_1.cpp:
    # order distinct algebraic values; enclose a nondyadic root, but preserve
    # an exactly representable repeated root as a singleton.
    a = Fraction(1, 2)
    b = a + Fraction(1, 2**20)
    p = _product((-a, 1), (-a, 1), (-b, 1), (1, 7), (1, 0, 1))
    binary = np.asarray(p, dtype=np.float64)
    assert list(map(Fraction, binary)) == p.tolist()
    bounds, counts = get_real_root_intervals(binary)
    assert counts.tolist() == [1, 2, 1]
    assert Fraction(bounds[0, 0]) < Fraction(-1, 7) < Fraction(bounds[0, 1])
    assert np.nextafter(bounds[0, 0], np.inf) == bounds[0, 1]
    assert list(map(Fraction, bounds[1])) == [a, a]
    assert list(map(Fraction, bounds[2])) == [b, b]


@pytest.mark.parametrize("scale", [False, True])
def test_qp_probability_simplex_face_transitions_and_certificate(scale):
    # QP_solver/test/QP_solver/test_solver_data/masters/cgal/
    # QP_center_of_gravity_simplex_n.mps uses sum(x)=1 plus nonnegative x.
    # The supported projection specializes it to 3D; manufacture points on
    # its facet, edge and vertex and prove optimality via the normal cone.
    rows = np.vstack((np.ones(3), -np.ones(3), -np.eye(3)))
    offsets = np.array([1., -1., 0., 0., 0.])
    order = np.array([4, 1, 3, 0, 2] if scale else [0, 1, 2, 3, 4])
    powers = np.array([2.0**80, 2.0**-80, 8., .125, 1.]) if scale else np.ones(5)
    optimum = np.array([[.125, .375, .5], [0, .25, .75], [0, 0, 1]])
    coefficients = np.array([[1., 0, 0, 0, 0], [1., 0, 2., 0, 0], [1., 0, 2., 3., 0]])
    query = optimum + coefficients @ rows
    assert np.all(rows @ optimum.T <= offsets[:, None])
    assert np.all((coefficients > 0).T <= (rows @ optimum.T == offsets[:, None]))
    x, distance, offsets_csr, indices = project(
        query, rows[order] * powers[:, None], offsets[order] * powers
    )
    np.testing.assert_array_equal(x, optimum)
    np.testing.assert_allclose(distance, np.linalg.norm(query - optimum, axis=1))
    for i in range(len(query)):
        actual = set(order[indices[offsets_csr[i]:offsets_csr[i + 1]]])
        assert actual == set(np.flatnonzero(coefficients[i]))


@pytest.mark.parametrize("imaginary", [0, 1])
def test_root_isolation_refuses_complex_dtype_without_discarding_information(imaginary):
    coefficients = np.array([-2 + imaginary * 1j, 0, 1], dtype=np.complex128)
    with pytest.raises(ValueError, match="real numeric"):
        get_real_root_intervals(coefficients)


def test_root_isolation_accepts_unaligned_real_array_and_readonly_integer_stride():
    raw = bytearray(1 + 3 * np.dtype(np.float64).itemsize)
    unaligned = np.ndarray(3, dtype=np.float64, buffer=raw, offset=1)
    unaligned[:] = [-4, 0, 1]
    integer = np.array([-4, 0, 0, 0, 1, 0], dtype=np.int16)[::2]
    integer.flags.writeable = False
    assert not unaligned.flags.aligned and not integer.flags.c_contiguous
    for p in (unaligned, integer):
        bounds, counts = get_real_root_intervals(p)
        np.testing.assert_array_equal(bounds, [[-2, -2], [2, 2]])
        np.testing.assert_array_equal(counts, [1, 1])


def test_qp_projection_is_translation_invariant_at_large_exact_coordinates():
    # QP_solver/test/QP_solver/test_solver_data/masters/cgal/
    # QP_translation_bug.mps guards shifted solver coordinates. Here all
    # translated coordinates remain exactly representable in binary64, so
    # the known optimum, distance and positive-multiplier support agree.
    normals = np.array([[1., 1., 0.], [0., 1., -1.], [-1., 0., 0.], [0., 0., 1.]])
    optimizer = np.array([2., 3., 5.])
    bounds = normals @ optimizer + [0., 0., 2., 4.]
    point = (optimizer + 2 * normals[0] + 3 * normals[1]).reshape(1, -1)
    shift = np.array([2.0**45, -2.0**46, 2.0**47])
    a = project(point, normals, bounds)
    b = project(point + shift, normals, bounds + normals @ shift)
    np.testing.assert_array_equal(a[0], optimizer.reshape(1, -1))
    np.testing.assert_array_equal(b[0] - shift, a[0])
    for x, y in zip(a[1:], b[1:]):
        np.testing.assert_array_equal(x, y)
    assert a[1][0] == pytest.approx(np.sqrt(38))
    assert a[3].tolist() == [0, 1]


def test_qp_rejects_jointly_infeasible_constraints_without_an_antiparallel_pair():
    # QP_solver/test/QP_solver/test_solver.cpp checks infeasible status. These
    # four planes are jointly impossible although every proper subset is
    # feasible. The sum of their normals is 0, and the bounds sum to -1.
    normals = np.vstack((-np.eye(3), np.ones(3)))
    bounds = np.array([0., 0., 0., -1.])
    witnesses = np.vstack((-np.eye(3), np.zeros(3)))
    for i, point in enumerate(witnesses):
        mask = np.arange(len(bounds)) != i
        assert np.all(normals[mask] @ point <= bounds[mask])
        assert normals[i] @ point > bounds[i]
    with pytest.raises(ValueError, match="intersection is empty"):
        project(np.empty((0, 3)), normals, bounds)
