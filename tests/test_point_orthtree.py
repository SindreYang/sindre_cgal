"""四叉/八叉树的精确分格、原始行映射及退化输入。"""

from itertools import product

import numpy as np
import pytest

from sindre_cgal.point_orthtree import partition_points


def verify(points, result, *, capacity, depth):
    b, p, c, ids = result
    dim = points.shape[1]
    assert b.shape == (len(p), 2, dim)
    assert c.shape == (len(p), 2**dim)
    assert ids.shape == (len(points),)
    assert b.dtype == np.float64 and p.dtype == c.dtype == ids.dtype == np.int32
    assert p[0] == -1
    assert np.array_equal(b[0, 0], points.min(0))
    assert np.array_equal(b[0, 1], points.max(0))
    assert np.all(c[ids] == -1)
    assert np.all(b[ids, 0] <= points) and np.all(points <= b[ids, 1])
    seen = [0]
    depths = [0] * len(p)
    counts = np.bincount(ids, minlength=len(p))
    for i, kids in enumerate(c):
        if kids[0] == -1:
            assert np.all(kids == -1)
            if counts[i] > capacity and depths[i] < depth:
                items = points[ids == i]
                assert np.all(items == items[0])
            continue
        assert np.all(kids > i)
        assert np.all(p[kids] == i)
        assert np.all(b[kids, 0] >= b[i, 0]) and np.all(b[kids, 1] <= b[i, 1])
        for k in kids:
            depths[k] = depths[i] + 1
        seen.extend(kids.tolist())
    assert sorted(seen) == list(range(len(p)))
    assert max(depths) <= depth


@pytest.mark.parametrize("dim", [2, 3])
def test_random_point_assignment_against_walk(dim):
    points = np.random.default_rng(97).integers(-8, 9, size=(400, dim)).astype(float)
    before = points.copy()
    points.setflags(write=False)
    result = partition_points(points, max_depth=7, max_points=6)
    verify(points, result, capacity=6, depth=7)
    b, _, c, ids = result
    # 随机整数输入的格边界都是精确二进制分数，可由坐标独立下行核对。
    for i, position in enumerate(points):
        node = 0
        while c[node, 0] != -1:
            middle = np.mean(b[node], axis=0)
            child = sum(int(position[d] >= middle[d]) << d for d in range(dim))
            node = c[node, child]
        assert node == ids[i]
    assert np.array_equal(points, before)


@pytest.mark.parametrize("dim", [2, 3])
def test_root_only_and_all_identical(dim):
    varied = np.array(list(product((0.0, 1.0), repeat=dim)))
    one = partition_points(varied, max_depth=0, max_points=1)
    verify(varied, one, capacity=1, depth=0)
    assert len(one[0]) == 1
    same = np.full((25, dim), 14.2)
    identical = partition_points(same, max_depth=30, max_points=1)
    verify(same, identical, capacity=1, depth=30)
    assert len(identical[0]) == 1


@pytest.mark.parametrize("dim", [2, 3])
def test_empty(dim):
    b, p, c, ids = partition_points(np.empty((0, dim)))
    assert b.shape == (0, 2, dim) and p.shape == ids.shape == (0,)
    assert c.shape == (0, 2**dim)


def test_degenerate_line_and_split_plane():
    points = np.array([[0, 7], [4, 7], [2, 7], [1, 7]], dtype=float)
    result = partition_points(points, max_depth=1, max_points=1)
    verify(points, result, capacity=1, depth=1)
    b, p, c, ids = result
    assert ids.tolist() == [c[0, 2], c[0, 3], c[0, 3], c[0, 2]]
    np.testing.assert_array_equal(b[:, :, 1], 7)


def test_extreme_coordinates_without_overflow():
    extent = np.finfo(float).max
    points = np.array([[-extent, 0, 0], [extent, 0, 0], [0, 0, 0], [0, 0, extent]])
    result = partition_points(points, max_depth=3, max_points=1)
    verify(points, result, capacity=1, depth=3)
    assert np.all(np.isfinite(result[0]))


def test_adjacent_floats_subdivide_even_if_boundary_rounds():
    x = np.nextafter(1.0, 2.0)
    points = np.array([[1.0, 0.0], [x, 0.0]])
    b, p, c, ids = partition_points(points, max_depth=30, max_points=1)
    verify(points, (b, p, c, ids), capacity=1, depth=30)
    assert ids[0] == c[0, 2] and ids[1] == c[0, 3]


@pytest.mark.parametrize("points", [[], np.zeros((10, 4)), [[1, np.nan]], [[np.inf, 0]]])
def test_invalid_points(points):
    with pytest.raises(ValueError):
        partition_points(points)


@pytest.mark.parametrize("params", [
    {"max_depth": -1}, {"max_depth": 31}, {"max_depth": True}, {"max_depth": 1.5},
    {"max_points": 0}, {"max_points": 2**31}, {"max_points": False},
])
def test_invalid_parameters(params):
    with pytest.raises((ValueError, TypeError)):
        partition_points([[0, 0]], **params)
