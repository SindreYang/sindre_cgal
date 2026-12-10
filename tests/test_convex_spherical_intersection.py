"""用独立 Fraction 平面投影与原生 Nef_S2 拓扑作交叉验证。"""

from fractions import Fraction
from math import gcd

import numpy as np
import pytest

from compas_cgal.convex_spherical_intersection import intersect_convex_spherical_polygons


def _z1(coords):
    return np.asarray([(*p, 1) for p in coords], dtype=np.float64)


def _uv(points):
    return [(Fraction(float(a)) / Fraction(float(c)), Fraction(float(b)) / Fraction(float(c))) for a, b, c in points]


def _turn(a, b, p):
    return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])


def _clip(rows, mask):
    """独立的 Fractions 半平面逐边裁切，不用原生叠置或交点枚举。"""
    for a, b in zip(mask, mask[1:] + mask[:1]):
        out = []
        for p, q in zip(rows, rows[1:] + rows[:1]):
            dp, dq = _turn(a, b, p), _turn(a, b, q)
            if dp >= 0:
                out.append(p)
            if dp * dq < 0:
                t = dp / (dp - dq)
                out.append(tuple(x + t * (y - x) for x, y in zip(p, q)))
        rows = out
    return list(dict.fromkeys(rows))


def _verify(a, b):
    expected = _clip(_uv(a), _uv(b))
    if 0 < len(expected) < 3:
        with pytest.raises(ValueError, match="Boundary-only"):
            intersect_convex_spherical_polygons(a, b)
        return False
    result = intersect_convex_spherical_polygons(a, b)
    recovered = [(Fraction(x, z), Fraction(y, z)) for x, y, z in result.exact_directions]
    assert len(recovered) == len(set(recovered)) and set(recovered) == set(expected)
    assert all(gcd(x, y, z) == 1 for x, y, z in result.exact_directions)
    assert result.unit_directions.shape == result.exact_directions.shape
    np.testing.assert_allclose(np.linalg.norm(result.unit_directions, axis=1), 1.0, atol=4e-16)
    if recovered:
        assert all(_turn(recovered[(i - 1) % len(recovered)], p, recovered[(i + 1) % len(recovered)]) > 0 for i, p in enumerate(recovered))
    return bool(expected)


A = _z1([(-2, -2), (2, -2), (2, 2), (-2, 2)])
B = _z1([(0, -3), (3, 0), (0, 3), (-3, 0)])


def test_intersection_of_two_quads_has_octagonal_boundary():
    _verify(A, B)
    ab = intersect_convex_spherical_polygons(A, B)
    ba = intersect_convex_spherical_polygons(B, A)
    assert len(ab.exact_directions) == 8
    np.testing.assert_equal(ab.exact_directions, ba.exact_directions)


def test_one_contained_and_equal():
    a = _z1([(-1, -1), (1, -1), (0, 1)])
    assert _verify(a, A)
    assert _verify(A, a)
    assert _verify(a, np.roll(a, 1, axis=0))
    assert _verify(A, np.roll(A, 1, axis=0))


def test_disjoint_and_only_boundary_contacts_are_distinct():
    assert not _verify(A, _z1([(5, 0), (6, 0), (6, 1), (5, 1)]))
    _verify(A, _z1([(2, -1), (3, -1), (3, 1), (2, 1)]))
    _verify(A, _z1([(2, 2), (4, 2), (4, 4), (2, 4)]))


def test_exact_scaling_and_nontrivial_projective_denominators():
    a = A * np.array([2.0, 0.5, 0.25, 8.0])[:, None]
    b = B * np.array([0.125, 4.0, 3.0, 1.0])[:, None]
    np.testing.assert_equal(intersect_convex_spherical_polygons(a, b).exact_directions, intersect_convex_spherical_polygons(A, B).exact_directions)
    _verify(A + np.array([0.25, 0.125, 0.0]), B + np.array([0.5, 0.0, 0.0]))
    _verify(A * np.ldexp(1.0, -800), B * np.ldexp(1.0, 800))


def test_seeded_convex_triangles_against_fraction_truth():
    rng = np.random.default_rng(7773)
    full = 0
    for _ in range(100):
        triangles = []
        while len(triangles) < 2:
            candidate = rng.integers(-9, 10, size=(3, 3)).astype(float)
            candidate[:, 2] = rng.integers(1, 10, size=3)
            sign = _turn(*_uv(candidate))
            if sign:
                triangles.append(candidate if sign > 0 else candidate[::-1])
        full += _verify(*triangles)
    assert full > 40


@pytest.mark.parametrize(
    "bad",
    [
        _z1([(0, 0), (1, 0), (2, 0)]),
        _z1([(0, 0), (0, 1), (1, 0)]),
        _z1([(0, 0), (1, 1), (1, 0), (0, 1)]),
        _z1([(0, 0), (1, 0), (1, 1), (0, 0)]),
        _z1([(0, 0), (3, 0), (1, 1), (3, 3), (0, 3)]),
        [[0, 0, 0], [1, 0, 1], [0, 1, 1]],
        [[0, 0, -1], [1, 0, 1], [0, 1, 1]],
        [[0, 0, 1], [np.inf, 0, 1], [0, 1, 1]],
        [[0, 0, 1], [np.nan, 0, 1], [0, 1, 1]],
        [[0, 0, 1], [1, 0, 1]],
        np.ones((33, 3)),
        [[1, 2], [3, 4], [5, 6]],
    ],
)
def test_invalid_chart_or_concave_inputs_rejected(bad):
    with pytest.raises(ValueError):
        intersect_convex_spherical_polygons(bad, A)
