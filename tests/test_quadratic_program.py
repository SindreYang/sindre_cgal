from fractions import Fraction as F

import numpy as np
import pytest

from sindre_cgal.quadratic_program import QuadraticProgram, solve_quadratic_program


@pytest.mark.parametrize("nonnegative",[False,True])
@pytest.mark.parametrize("pricing",["bland","dantzig","partial_dantzig","filtered_dantzig",
                                    "partial_filtered_dantzig","default"])
def test_linear_optimal_dual_and_basis(nonnegative,pricing):
    # Upstream optimality_certificate.cpp, with a redundant equality row.
    a = [[1,3],[-1,1],[1,0]]
    b = [1,-1,1]
    opts = {"nonnegative":True} if nonnegative else {"lower":0}
    model = QuadraticProgram([1,2],a,b,relations=["<=","<=","=="],**opts)
    solution = model.solve(pricing=pricing)
    answer = solution.get_result()
    assert answer["status"] == "optimal" and answer["objective"] == F(1)
    assert answer["variables"] == (F(1),F(0))
    assert answer["iterations"] >= 0
    assert isinstance(answer["certificate"][0], F)
    y0,y1,y2 = answer["certificate"]
    assert y0 >= 0 and y1 >= 0
    assert y0-y1+y2 >= -1 and 3*y0+y1 >= -2
    assert y0-y1+y2 == -answer["objective"]
    assert all(0 <= i < 2 for i in answer["basic_variables"])
    assert all(0 <= i < 3 for i in answer["basic_constraints"])
    assert 0 in answer["basic_variables"]
    assert model.verify(solution)
    incompatible = QuadraticProgram([1,2],a,[1,-1,2],relations=["<=","<=","=="],**opts)
    assert not incompatible.verify(solution)
    assert model.verify(solution) and solution.get_result() == answer


@pytest.mark.parametrize("nonnegative",[False,True])
def test_qp_cross_terms_zero_rank_and_exact_values(nonnegative):
    # PSD rank-one Hessian. y=0 makes x=1/3; ensure CGAL's 2D conversion is not off by two.
    h = [[6,6],[6,6]]
    opts = {"nonnegative":True} if nonnegative else {"lower":0.0}
    p = QuadraticProgram([-2,-2],[[0,1]],[0],hessian=h,relations="==",constant=1,**opts)
    result = p.solve()
    out = result.get_result()
    assert out["variables"] == (F(1,3),F(0))
    assert out["objective"] == F(2,3)
    assert p.verify(result)


def test_free_and_fixed_variable_bounds_and_binary_roundtrip():
    out = solve_quadratic_program([1,1],lower=[float("-inf"),2],upper=[-1,2],
                                  A=[[1,0]],b=[-3],relations=">=",constant=.1)
    assert out["variables"] == (F(-3),F(2))
    assert out["objective"] == F(.1)-1


@pytest.mark.parametrize("nonnegative",[False,True])
@pytest.mark.parametrize("quadratic",[False,True])
def test_infeasible_certificate_uses_input_rows(nonnegative,quadratic):
    # LP dimensions and Farkas certificate from the upstream example.
    a = [[1,-2],[-1,3]]
    b = [1,-2]
    opts = {"nonnegative":True} if nonnegative else {"lower":0}
    if quadratic:
        opts["hessian"] = np.eye(2)
    model = QuadraticProgram([0,0],a,b,**opts)
    sol = model.solve()
    result = sol.get_result()
    assert result["status"] == "infeasible" and result["objective"] is None
    assert result["variables"] is None
    y0,y1 = result["certificate"]
    assert y0 >= 0 and y1 >= 0
    assert y0-y1 >= 0 and -2*y0+3*y1 >= 0 and y0-2*y1 < 0
    assert model.verify(sol)


@pytest.mark.parametrize("nonnegative",[False,True])
def test_qp_unbounded_flat_direction_has_feasible_base(nonnegative):
    opts = {"nonnegative":True} if nonnegative else {"lower":[-np.inf,0.]}
    a = [[0,1]]
    model = QuadraticProgram([0,-1],a,[2],relations=">=",hessian=[[2,0],[0,0]],**opts)
    solved = model.solve()
    result = solved.get_result()
    assert result["status"] == "unbounded"
    assert result["objective"] is None and result["basic_constraints"] is None
    assert result["variables"][1] >= 2
    assert result["certificate"][0] == 0 and result["certificate"][1] > 0
    assert model.verify(solved)
    assert not QuadraticProgram([0,1],a,[2],relations=">=",hessian=[[2,0],[0,0]],**opts).verify(solved)


@pytest.mark.parametrize("h",[[[0,1],[1,0]],[[1,2],[2,1]],[[1,0],[1,1]]])
def test_qp_rejects_nonconvex_or_asymmetric_model(h):
    with pytest.raises(ValueError,match="semidefinite|symmetric"):
        QuadraticProgram([1,1],hessian=h)


def test_safe_bounds_pricing_and_model_lifetime():
    with pytest.raises(ValueError,match="bounds"):
        QuadraticProgram([1],lower=2,upper=1)
    with pytest.raises(ValueError,match="bounds"):
        QuadraticProgram([1],nonnegative=True,lower=0)
    with pytest.raises(ValueError,match="relation"):
        QuadraticProgram([1],[[1]],[1],relations=["?"])
    with pytest.raises(ValueError,match="finite"):
        QuadraticProgram([np.nan])
    with pytest.raises(ValueError,match="pricing"):
        QuadraticProgram([1]).solve(pricing="other")
    tiny = QuadraticProgram([2.0**-300],lower=1)
    with pytest.raises(ValueError,match="non-filtered"):
        tiny.solve(pricing="filtered_dantzig")
    sol = QuadraticProgram([-1],lower=0,upper=1).solve()
    assert sol.get_result()["variables"] == (F(1),)
    assert QuadraticProgram([-1],lower=0,upper=1).verify(sol)
    # The specialized or objective mode cannot reinterpret a different native certificate.
    assert not QuadraticProgram([-1],[[1]],[1],nonnegative=True).verify(sol)
