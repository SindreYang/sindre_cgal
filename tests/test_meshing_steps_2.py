"""原生逐步约束细化、边界守恒和显式种子回归。"""

import numpy as np
import pytest

from sindre_cgal.triangulation import PlanarConformingMesher2, PlanarDelaunayRefiner2, refined_delaunay_mesh


SQUARE = [[0, 0], [4, 0], [4, 4], [0, 4]]


def _done(state):
    for _ in range(512):
        if state.step(8):
            assert state.is_done()
            return state.get_mesh()
    pytest.fail("Native mesher did not finish in the fixture's step budget")


def _area(mesh):
    v, f = mesh
    points = v[f, :2]
    u, w = points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]
    return (u[:, 0] * w[:, 1] - u[:, 1] * w[:, 0]).sum() / 2


def test_conforming_gabriel_step_uses_native_distinct_criterion():
    p = [[2, 0.1]]
    delaunay = PlanarConformingMesher2(SQUARE, p)
    gabriel = PlanarConformingMesher2(SQUARE, p, criterion="gabriel")
    assert delaunay.get_criteria_status() == (True, False)
    assert gabriel.get_criteria_status() == (True, False)
    assert len(delaunay.get_mesh()[0]) == 5
    assert len(_done(delaunay)[0]) == 5
    v, f = _done(gabriel)
    assert len(v) == 6 and len(f) == 5
    assert gabriel.get_criteria_status() == (True, True)
    assert _area((v, f)) == pytest.approx(16)


def test_refine_step_preserves_default_ring_and_holes():
    hole = [[1, 1], [3, 1], [3, 3], [1, 3]]
    refiner = PlanarDelaunayRefiner2(SQUARE, holes=[hole], maxlength=1.25)
    before = refiner.get_mesh()
    v, f = _done(refiner)
    assert len(v) > len(before[0])
    assert _area((v, f)) == pytest.approx(12)
    edges = np.roll(v[f], 1, axis=1) - v[f]
    assert np.linalg.norm(edges, axis=2).max() <= 1.25 + 1e-12
    direct = refined_delaunay_mesh(SQUARE, holes=[hole], maxlength=1.25)
    assert _area(direct) == pytest.approx(12)
    assert len(direct[1]) == len(f)


def test_explicit_seed_selects_one_constrained_component():
    split = [[[2, 0], [2, 4]]]
    left = PlanarDelaunayRefiner2(SQUARE, curves=split, maxlength=1.5, seeds=[[0.37, 0.82]], seed_mode="include")
    right = PlanarDelaunayRefiner2(SQUARE, curves=split, maxlength=1.5, seeds=[[0.37, 0.82]], seed_mode="exclude")
    for session, direction in ((left, -1), (right, 1)):
        result = _done(session)
        v, f = result
        assert _area(result) == pytest.approx(8)
        assert (direction * (v[f, 0].mean(axis=1) - 2) > 0).all()
    with pytest.raises(ValueError, match="Seeds"):
        PlanarDelaunayRefiner2(SQUARE, curves=split, seeds=[[2, 2]], seed_mode="include")
