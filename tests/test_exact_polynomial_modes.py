from fractions import Fraction

import pytest

from sindre_cgal.polynomial_algorithms import ExactPolynomial


def test_dense_sparse_exact_multivariate_coefficients_degree():
    a = ExactPolynomial([[1, -2, 0], [0, 0, 0], [2**63 + 3, 0, 2]])
    b = ExactPolynomial({(0, 0): 1, (0, 1): -2, (2, 0): 2**63 + 3, (2, 2): 2}, dimension=2)
    assert a.get_terms() == b.get_terms()
    assert a.get_coefficient((2, 0)) == Fraction(2**63 + 3)
    assert a.get_coefficient((1, 1)) == 0
    assert a.get_degree(axis=1) == 2
    assert a.get_degree() == 4
    assert ExactPolynomial({}, dimension=3).get_degree() == -1


def test_variable_order_evaluate_substitute_and_homogeneous():
    f = ExactPolynomial({(2, 0): 2, (0, 1): -3, (0, 0): Fraction(1, 2)}, dimension=2)
    assert f.evaluate([2, 3]) == Fraction(-1, 2)
    assert f.evaluate([2, 3], homogeneous=2) == -8
    assert f.permute_variables([1, 0]).evaluate([3, 2]) == f.evaluate([2, 3])
    h = f.substitute({0: Fraction(1, 2)})
    assert h.evaluate([123, 3]) == f.evaluate([Fraction(1, 2), 3])
    r = ExactPolynomial({(0, 1, 2): 7, (1, 0, 0): 1}, dimension=3).substitute({1: 3, 0: 2})
    assert r.get_terms() == {(0, 0, 2): 21, (0, 0, 0): 2}


@pytest.mark.parametrize("mode,value,shifted", [
    ("translate", 2, { (0,): 3, (1,): 1 }),
    ("scale", 3, { (0,): 1, (1,): 3 }),
    ("invert", 0, { (0,): 1, (1,): 1 }),
    ("shift", 2, { (2,): 1, (3,): 1 }),
])
def test_native_polynomial_transforms(mode, value, shifted):
    p = ExactPolynomial([1, 1])
    assert p.transform(mode, value=value).get_terms() == shifted


def test_integral_pseudo_division_and_univariate_content():
    a = ExactPolynomial({(1, 1): 1, (0, 1): -1, (1, 0): 1, (0,0): -1}, dimension=2)
    b = ExactPolynomial({(0, 1): 1, (0,0): 1}, dimension=2)
    assert a.divide(b).get_terms() == {(0,0): -1, (1,0): 1}
    c = a.get_content()
    assert c.dimension == 1 and c.evaluate([1]) == 0 and c.get_degree() == 1
    p = ExactPolynomial([1, 0, 2])
    q = ExactPolynomial([1, 2])
    h, r, m = p.pseudo_divide(q)
    for x in (Fraction(1, 7), -2, 0, 9):
        assert m*p.evaluate([x]) == h.evaluate([x])*q.evaluate([x])+r.evaluate([x])
    with pytest.raises(ValueError, match="exact"):
        p.divide(q)


@pytest.mark.parametrize("mode", ["polynomials", "cofactors", "principal"])
def test_subresultant_native_forms_exact(mode):
    p, q = ExactPolynomial([-2,0,1]), ExactPolynomial([-1,1])
    result = p.get_subresultants(q, mode=mode)
    if mode == "polynomials":
        assert result[0].evaluate([12]) == -1
    elif mode == "cofactors":
        rows, left, right = result
        assert rows[0].evaluate([12]) == -1
        for r,a,b in zip(rows,left,right):
            assert r.evaluate([3]) == p.evaluate([3])*a.evaluate([3])+q.evaluate([3])*b.evaluate([3])
    else:
        assert result[0] == -1


@pytest.mark.parametrize("mode", ["polynomials", "cofactors", "principal"])
def test_sturm_habicht_native_forms_exact(mode):
    p = ExactPolynomial([-2,0,1])
    result = p.get_sturm_habicht(mode=mode)
    if mode == "polynomials":
        assert any(x.get_terms() == p.get_terms() for x in result)
    elif mode == "cofactors":
        rows, left, right = result
        assert rows and len(rows)==len(left)==len(right)
        for r,a,b in zip(rows,left,right):
            assert r.evaluate([3]) == p.evaluate([3])*a.evaluate([3])+6*b.evaluate([3])
    else:
        assert len(result) == 3 and result[-1] == 1
