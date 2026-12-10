"""精确属二基本域、翻边、闭合邻接和双曲边长。"""
from fractions import Fraction

import numpy as np
import pytest

from sindre_cgal.hyperbolic_surface import (
    generate_genus2_hyperbolic_domain,
    triangulate_genus2_hyperbolic_domain,
)


def assert_genus_two(t):
    assert t.lifted_faces.shape == (6, 3, 2)
    p = t.lifted_faces
    q = p[:, [1, 2, 0]]
    assert np.all(np.sum(p * p, axis=2) < 1)
    edge_metric = np.sum((p - q)**2, axis=-1) / (
        (1 - np.sum(p * p, axis=-1)) * (1 - np.sum(q * q, axis=-1))
    )
    assert np.all(edge_metric > 0)
    np.testing.assert_allclose(
        edge_metric, edge_metric[t.neighbor_faces, t.neighbor_sides], rtol=1e-11, atol=1e-14
    )
    np.testing.assert_array_equal(np.bincount(t.edge_ids.flat), np.full(9, 2))
    for f in range(6):
        for s in range(3):
            g, u = t.neighbor_faces[f, s], t.neighbor_sides[f, s]
            assert (g, u) != (f, s)
            assert (t.neighbor_faces[g, u], t.neighbor_sides[g, u]) == (f, s)
            assert t.edge_ids[f, s] == t.edge_ids[g, u]
    # 逆向粘合所有三角形边，独立验证不是同样 Euler 数的错误拓扑。
    root = list(range(18))

    def find(i):
        while root[i] != i:
            i = root[i]
        return i

    for f in range(6):
        for s in range(3):
            g, u = t.neighbor_faces[f, s], t.neighbor_sides[f, s]
            root[find(f * 3 + s)] = find(g * 3 + ((u + 1) % 3))
    assert len({find(i) for i in range(18)}) == 1


@pytest.mark.parametrize("seed, expected_flips", [(9, 5), (50, 11), (101, 6)])
def test_matches_native_fixed_seed_witness(seed, expected_flips):
    domain = generate_genus2_hyperbolic_domain(seed)
    assert domain.shape == (4, 2) and all(isinstance(x, Fraction) for x in domain.flat)
    result = triangulate_genus2_hyperbolic_domain(domain)
    assert result.flips == expected_flips
    assert_genus_two(result)


def test_custom_rotated_domain_is_exact_and_preserves_hyperbolic_lengths():
    domain = generate_genus2_hyperbolic_domain(25)
    exact_rotation = np.array([[Fraction(3, 5), Fraction(-4, 5)], [Fraction(4, 5), Fraction(3, 5)]])
    result = triangulate_genus2_hyperbolic_domain(domain)
    rotated = triangulate_genus2_hyperbolic_domain(domain @ exact_rotation.T)
    assert_genus_two(rotated)
    assert rotated.flips == result.flips
    def lengths(charts):
        p = charts.lifted_faces
        q = p[:, [1, 2, 0]]
        return np.sort((np.sum((p-q)**2, axis=-1)
                        / ((1-np.sum(p*p, axis=-1)) * (1-np.sum(q*q, axis=-1)))).ravel())

    np.testing.assert_allclose(lengths(result), lengths(rotated), rtol=1e-11, atol=1e-14)


def test_bad_area_and_clockwise_are_not_silently_projected():
    base = generate_genus2_hyperbolic_domain(9)
    with pytest.raises(ValueError, match="area"):
        triangulate_genus2_hyperbolic_domain(base * Fraction(99, 100))
    with pytest.raises(ValueError, match="area"):
        triangulate_genus2_hyperbolic_domain(base.astype(float))
    with pytest.raises(ValueError, match="convex"):
        triangulate_genus2_hyperbolic_domain(base[::-1])


@pytest.mark.parametrize("seed", [True, -1, 2**32])
def test_bad_seed(seed):
    with pytest.raises(ValueError, match="seed"):
        generate_genus2_hyperbolic_domain(seed)


@pytest.mark.parametrize("malformed", [[], np.zeros((8, 2)), np.full((4, 2), np.nan),
                                      np.full((4, 2), Fraction(1, 10**80), dtype=object)])
def test_bad_domain_input(malformed):
    with pytest.raises(ValueError):
        triangulate_genus2_hyperbolic_domain(malformed)
