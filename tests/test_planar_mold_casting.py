"""单模脱模的精确边条件、顺逆绕序和区间端点回归。"""

import numpy as np
import pytest

from compas_cgal.planar_mold_casting import get_mold_pullout_edges
from compas_cgal.planar_mold_casting import get_mold_pullout_ranges


SQUARE = np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
TRIANGLE = np.array([[0, 0], [1, 0], [1, 1]])
STAR = np.array([[-1, 0], [-7, 7], [0, 1], [7, 7], [1, 0], [7, -7], [0, -1], [-7, -7]])


def oracle(polygon, directions):
    """方向必须严格跨出一条边，并在所有其他边上指向内侧或相切。"""
    a, b = polygon, np.roll(polygon, -1, axis=0)
    orientation = np.sign(np.sum(a[:,0]*b[:,1] - a[:,1]*b[:,0]))
    e = b-a
    scores = orientation*(e[:,0]*directions[:,1,None] - e[:,1]*directions[:,0,None])
    return [int(which[0]) if len(which) == 1 else -1
            for which in map(np.flatnonzero, scores < 0)]


def test_square_only_axis_directions():
    d = np.array([[0, -7], [1, 0], [0, 1], [-1, 0], [1, 1], [-1, -1]])
    assert get_mold_pullout_edges(SQUARE, d).tolist() == [0, 1, 2, 3, -1, -1]
    ids, dirs, refs = get_mold_pullout_ranges(SQUARE)
    assert ids.tolist() == [0, 1, 2, 3]
    assert np.array_equal(dirs[:, 0], dirs[:, 1])
    assert np.array_equal(dirs[:, 0], [[0, -1], [1, 0], [0, 1], [-1, 0]])
    assert refs.shape == (4, 2, 2)


@pytest.mark.parametrize("reverse", [False, True])
def test_trimmed_endpoint_ranges_and_origin_ids(reverse):
    p = TRIANGLE[::-1] if reverse else TRIANGLE
    e, vectors, refs = get_mold_pullout_ranges(np.vstack((p, p[0])))
    assert e.tolist() == [0, 1, 2]
    assert e.dtype == refs.dtype == np.int32 and vectors.dtype == np.float64
    for edge, d, r in zip(e, vectors, refs):
        source = np.array([(p[(j+1) % len(p)]-p[j])*sign for j, sign in r])
        assert get_mold_pullout_edges(p, source).tolist() == [edge, edge]
        np.testing.assert_array_equal(source/np.max(np.abs(source), axis=1, keepdims=True), d)
        assert get_mold_pullout_edges(p, [source.sum(axis=0)]).tolist() == [edge]
        assert d[0,0]*d[1,1]-d[0,1]*d[1,0] < 0  # 顺时针端点
    assert get_mold_pullout_edges(p, np.empty((0, 2))).shape == (0,)


def test_undercut_star_has_no_directions():
    ids, directions, refs = get_mold_pullout_ranges(STAR)
    assert ids.shape == (0,) and directions.shape == refs.shape == (0, 2, 2)
    assert get_mold_pullout_edges(STAR, [[0, 1], [1, 0], [-2, 3]]).tolist() == [-1, -1, -1]


@pytest.mark.parametrize("reverse", [False, True])
def test_integer_direction_oracle_for_simple_concave_polygons(reverse):
    rng = np.random.default_rng(1021 + reverse)
    accepted = 0
    for _ in range(160):
        x = np.arange(7)
        p = np.vstack((np.column_stack((x, rng.integers(-20, -1, len(x)))),
                       np.column_stack((x[::-1], rng.integers(1, 20, len(x))))))
        deltas = np.roll(p, -1, axis=0)-p
        next_edges = np.roll(deltas, -1, axis=0)
        if np.any(deltas[:,0]*next_edges[:,1]-deltas[:,1]*next_edges[:,0] == 0):
            continue
        if reverse:
            p = p[::-1]
        d = rng.integers(-20, 21, size=(60, 2))
        d = np.vstack((d[np.any(d != 0, axis=1)], deltas, -deltas))
        assert get_mold_pullout_edges(p, d).tolist() == oracle(p, d)
        accepted += 1
    assert accepted >= 20


def test_large_extreme_and_almost_tangent_exact_queries():
    top = np.finfo(float).max
    tiny = np.nextafter(0., 1.)
    p = np.array([[-top, -top], [top, -top], [top, top], [-top, top]])
    assert get_mold_pullout_edges(p, [[1, 0], [1, tiny], [0, -1]]).tolist() == [1, -1, 0]
    ids,directions,_ = get_mold_pullout_ranges(p)
    assert ids.tolist() == [0, 1, 2, 3] and np.isfinite(directions).all()


@pytest.mark.parametrize("p", [[], [[0, 0], [1, 0], [2, 0]], [[0, 0], [1, 1], [0, 1], [1, 0]],
                               [[0, 0], [0.5, 0], [1, 0], [1, 1], [0, 1]],
                               [[0, 0], [1, 0], [1, 0], [1, 1]], [[0, 0], [1, np.nan], [1, 1]]])
def test_bad_polygons(p):
    with pytest.raises(ValueError):
        get_mold_pullout_ranges(p)


@pytest.mark.parametrize("d", [[1, 0], [[0, 0]], [[np.inf, 1]], [[0, 0, 1]]])
def test_bad_directions(d):
    with pytest.raises(ValueError):
        get_mold_pullout_edges(SQUARE, d)


def test_concave_polygons_with_a_known_opening_and_endpoint_witnesses():
    rng = np.random.default_rng(214)
    found = 0
    for _ in range(64):
        x = np.arange(8)[::-1]
        p = np.vstack(([[0, 0], [7, 0]], np.column_stack((x, rng.integers(2, 50, len(x))))))
        delta = np.roll(p, -1, axis=0)-p
        follow = np.roll(delta, -1, axis=0)
        if np.any(delta[:,0]*follow[:,1]-delta[:,1]*follow[:,0] == 0):
            continue
        directions = np.vstack(([[0, -1]], delta, -delta, rng.integers(-10, 11, size=(20, 2))))
        directions = directions[np.any(directions != 0, axis=1)]
        out = get_mold_pullout_edges(p, directions).tolist()
        assert out == oracle(p, directions) and out[0] == 0
        ids, _, refs = get_mold_pullout_ranges(p)
        for edge, r in zip(ids, refs):
            tangents = np.array([delta[j]*sign for j, sign in r])
            assert get_mold_pullout_edges(p, tangents).tolist() == [edge, edge]
        found += 1
    assert found >= 35
