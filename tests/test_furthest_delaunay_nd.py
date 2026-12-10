"""精确外接球包含关系的独立验算。"""

from fractions import Fraction
from itertools import combinations

import numpy as np
import pytest

from compas_cgal.furthest_delaunay_nd import get_furthest_delaunay_triangulation


def circumsphere(simplex):
    """用独立有理数消元构造外接球；仿射退化返回 None。"""
    origin, *other = simplex
    rows = [[2 * (b - a) for a, b in zip(origin, p)] + [sum(b*b - a*a for a, b in zip(origin, p))]
            for p in other]
    d = len(origin)
    for i in range(d):
        pivot = next((j for j in range(i, d) if rows[j][i]), None)
        if pivot is None:
            return None
        rows[i], rows[pivot] = rows[pivot], rows[i]
        pp = rows[i][i]
        rows[i] = [x / pp for x in rows[i]]
        for j in range(d):
            if j != i:
                ratio = rows[j][i]
                rows[j] = [x - y * ratio for x, y in zip(rows[j], rows[i])]
    center = [r[-1] for r in rows]
    radius = sum((a - b)**2 for a, b in zip(origin, center))
    return center, radius


def verify(points, expect_complete=True):
    """逐个验证返回球和输入编号；一般位置可穷举确认无遗漏。"""
    cells, reps = get_furthest_delaunay_triangulation(points)
    assert cells.dtype == reps.dtype == np.int32
    p = [[Fraction(x.item()) for x in row] for row in points]
    assert reps.tolist() == [p.index(row) for row in p]
    actual = {tuple(sorted(row)) for row in cells.tolist()}
    test_candidates = (combinations(sorted(set(reps)), len(p[0]) + 1) if expect_complete else actual)
    expected = set()
    for indices in test_candidates:
        sphere = circumsphere([p[i] for i in indices])
        if sphere is None:
            assert indices not in actual
            continue
        center, radius = sphere
        if all(sum((a - b)**2 for a, b in zip(q, center)) <= radius for q in p):
            expected.add(indices)
    assert actual == expected and len(actual) == len(cells)
    return cells, reps


@pytest.mark.parametrize("d", [4, 5, 8])
def test_simplex_and_duplicate(d):
    """所有源点共球；重复行指向第一个输入。"""
    p = np.vstack([np.zeros(d, dtype=int), np.eye(d, dtype=int), np.zeros(d, dtype=int)])
    c, r = verify(p)
    assert len(c) == 1 and r[-1] == 0


def test_int64_large_offset_does_not_merge_rows():
    """大于 2^53 的相邻整数坐标不得被合并。"""
    p = np.vstack([np.zeros(4, dtype=np.int64), np.eye(4, dtype=np.int64) * 7, [1, 1, 1, 1]])
    p += np.array([2**62, -(2**62), -2**63, 2**63 - 16], dtype=np.int64)
    c, r = verify(p)
    assert len(c) == 1 and 5 not in c and r.tolist() == list(range(6))


@pytest.mark.parametrize("as_float", [False, True])
def test_random_general_position(as_float):
    """固定通用位置同时覆盖精确整数和 float64。"""
    p = np.random.default_rng(123).integers(-21, 22, size=(9, 4))
    if as_float:
        p = p.astype(float) / 13
    c, _ = verify(p)
    assert len(c) > 1


def test_cospherical_degeneracy():
    """四维相对坐标轴上的八点共球，可有多个等价单元。"""
    p = np.vstack([-np.eye(4, dtype=int), np.eye(4, dtype=int)])
    c, _ = verify(p, expect_complete=False)
    assert len(c) > 1


def test_extreme_binary_scales():
    """抬升平方在精确数域执行，float64 上下溢不影响结果。"""
    source = np.vstack([np.zeros(4), np.eye(4) * 4, [1, 1, 1, 0]])
    for scale in (np.nextafter(0.0, 1.0), 1e300):
        c, _ = verify(source * scale)
        assert len(c) == 1 and 5 not in c


@pytest.mark.parametrize("shape", [(4, 4), (9, 3), (9, 9), (7, 4)])
def test_invalid_rank_or_shape(shape):
    with pytest.raises(ValueError, match="Expected|span|affine"):
        get_furthest_delaunay_triangulation(np.zeros(shape))


def test_invalid_values():
    with pytest.raises(ValueError, match="capacity"):
        get_furthest_delaunay_triangulation(np.full((5, 4), 2**63, dtype=np.uint64))
    with pytest.raises(ValueError, match="finite"):
        get_furthest_delaunay_triangulation(np.full((5, 4), np.nan))


def test_cross_polytope_coverage_with_internal_points():
    """以已知四维体积核对最远点单元完整覆盖凸包。"""
    p = np.vstack([-np.eye(4), np.eye(4), np.zeros(4), [0.125, 0.125, 0.125, 0.125]])
    cells, _ = verify(p, expect_complete=False)
    assert cells.max() < 8
    simplex_edges = p[cells[:, 1:]] - p[cells[:, :1]]
    det = np.linalg.det(simplex_edges)
    assert np.all(det > 0)
    assert det.sum() == pytest.approx(16)
