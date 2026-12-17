"""四叉/八叉树的精确分格、原始行映射及退化输入。"""

from itertools import product

import numpy as np
import pytest

from sindre_cgal.point_orthtree import PointOrthtree, partition_mesh_faces, partition_points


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


@pytest.mark.parametrize("points", [[], np.zeros((10, 7)), [[1, np.nan]], [[np.inf, 0]]])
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

@pytest.mark.parametrize("dim", [4, 5, 6])
def test_high_dimensional_points_and_empty_tree(dim):
    rng = np.random.default_rng(742)
    points = rng.integers(-6, 7, (42, dim)).astype(float)
    result = partition_points(points, max_depth=4, max_points=3)
    verify(points, result, capacity=3, depth=4)
    assert len(result[0]) > 1
    empty = partition_points(np.empty((0, dim)))
    assert empty[0].shape == (0, 2, dim)
    assert empty[2].shape == (0, 2**dim)


def test_point_orthtree_grade_balances_face_adjacency():
    points = np.array([[0, 0, 0], [1, 1, 1], [.49, .22, .22], [.498, .22, .22],
                       [.499, .22, .22], [.75, .25, .25], [.2, .8, .75]])
    ordinary = partition_points(points, max_points=1)
    tree = PointOrthtree(points, max_points=1, graded=True)
    bounds, parent, children, leaf = tree.get_partition()
    assert len(bounds) > len(ordinary[0])
    # 分级只能在原节点后增加子孙；已有边界和点索引不消失。
    np.testing.assert_array_equal(bounds[:len(ordinary[0])], ordinary[0])
    np.testing.assert_array_equal(tree.locate(points), leaf)
    depth = np.zeros(len(parent), dtype=int)
    for n, p in enumerate(parent[1:], start=1):
        depth[n] = depth[p] + 1
    ids = np.flatnonzero(children[:, 0] == -1)
    b = bounds[ids]
    for axis in range(3):
        other = [d for d in range(3) if d != axis]
        lo, hi = b[:, 0, :][:, other], b[:, 1, :][:, other]
        overlap = np.minimum(hi[:, None], hi[None, :]) - np.maximum(lo[:, None], lo[None, :])
        touches = (b[:, None, 1, axis] == b[None, :, 0, axis]) & np.all(overlap > 0, axis=-1)
        assert np.all(np.abs(depth[ids, None] - depth[None, ids])[touches] <= 1)


@pytest.mark.parametrize("dim", [2, 3])
def test_location_empty_outside_boundary_and_reuse(dim):
    points = np.array(list(product([0.0, 2.0], repeat=dim)))
    tree = PointOrthtree(points, max_depth=1, max_points=1)
    b, _, c, leaf = tree.get_partition()
    np.testing.assert_array_equal(tree.locate(points), leaf)
    middle_hi = c[0, -1]
    assert tree.locate(np.array([[1] * dim, [3] * dim])).tolist() == [middle_hi, -1]
    points.fill(42)
    assert tree.locate(np.array([[0] * dim]))[0] == c[0, 0]
    assert (b[0] == [[0] * dim, [2] * dim]).all()
    empty = PointOrthtree(np.empty((0, dim)))
    assert empty.locate(points).tolist() == [-1] * len(points)


@pytest.mark.parametrize("dim", [2, 3])
def test_knn_and_open_radius_against_brute_force(dim):
    rng = np.random.default_rng(858)
    points = rng.integers(-9, 10, (200, dim)).astype(float)
    points[:3] = 0
    tree = PointOrthtree(points, max_points=3)
    for query in (np.zeros(dim), np.arange(dim) + 0.3, np.full(dim, 15.)):
        dist = np.square(points - query).sum(axis=1)
        ids, squares = tree.get_knn(query, 7)
        np.testing.assert_allclose(squares, np.sort(dist)[:7], rtol=1e-14, atol=1e-14)
        np.testing.assert_allclose(squares, dist[ids], rtol=1e-14, atol=1e-14)
        assert len(set(ids)) == 7
        ids, squares = tree.get_in_radius(query, 3)
        assert sorted(ids) == np.flatnonzero(dist < 9).tolist()
        np.testing.assert_allclose(squares, np.sort(dist[dist < 9]), rtol=1e-14, atol=1e-14)
        ids, squares = tree.get_knn_in_radius(query, 4, 3)
        np.testing.assert_allclose(squares, np.sort(dist[dist < 9])[:4], rtol=1e-14, atol=1e-14)
        np.testing.assert_allclose(squares, dist[ids], rtol=1e-14, atol=1e-14)
    assert len(tree.get_knn(np.zeros(dim), len(points) + 1)[0]) == len(points)
    assert len(tree.get_in_radius(np.zeros(dim), 0)[0]) == 0


@pytest.mark.parametrize("dim", [2, 3])
def test_radius_boundary_and_ball_touch_all_leaf_cells(dim):
    points = np.array(list(product([0., 1.], repeat=dim)))
    tree = PointOrthtree(points, max_depth=1, max_points=1)
    b, _, c, _ = tree.get_partition()
    assert tree.get_in_radius(np.zeros(dim), 1)[0].tolist() == [0]
    assert tree.get_knn_in_radius(np.zeros(dim), 3, 1)[0].tolist() == [0]
    leaves = np.flatnonzero(c[:, 0] == -1)
    for center, radius in ((np.full(dim, .5), 0.), (np.zeros(dim), .5),
                           (np.array([2.] + [.5] * (dim - 1)), 1.), (np.full(dim, 2.), .25)):
        nearest_box = np.clip(center, b[leaves, 0], b[leaves, 1])
        expected = leaves[np.square(nearest_box - center).sum(axis=1) <= radius**2]
        np.testing.assert_array_equal(tree.get_intersected_leaves(center, radius), expected)


@pytest.mark.parametrize("dim", [2, 3])
def test_empty_tree_neighbors_and_invalid_query_parameters(dim):
    tree = PointOrthtree(np.empty((0, dim)))
    q = np.zeros(dim)
    for indices, distance in (tree.get_knn(q, 1), tree.get_in_radius(q, 1), tree.get_knn_in_radius(q, 1, 1)):
        assert indices.shape == distance.shape == (0,)
        assert indices.dtype == np.int32 and distance.dtype == np.float64
    assert tree.get_intersected_leaves(q, 1).shape == (0,)
    with pytest.raises(ValueError):
        tree.get_knn(q, 0)
    with pytest.raises(ValueError):
        tree.get_knn(np.full(dim, np.nan), 1)
    with pytest.raises(ValueError):
        tree.get_knn_in_radius(q, 1, -1)
    with pytest.raises(ValueError):
        tree.get_intersected_leaves(q, np.inf)


def test_mesh_face_partition_preserves_rows_and_multiple_leaf_membership():
    vertices = np.array([[0, 0, 0], [4, 0, 0], [0, 4, 0], [0, 0, 4]], dtype=float)
    triangles = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    bounds, parent, children, offsets, indices = partition_mesh_faces(
        vertices, triangles, max_depth=1, max_faces=1
    )
    assert len(bounds) == 9
    assert offsets.shape == (10,) and indices.dtype == np.int32
    assert offsets[0] == offsets[1] == 0  # 非叶不发布重复的父内容。
    assert offsets[-1] == len(indices)
    assert np.all(parent[children[0]] == 0)
    assert set(indices) == set(range(4))
    assert len(indices) > 4
    last = children[0, 7]
    assert offsets[last] == offsets[last+1]  # x+y+z>=6 不可能命中这个四面体。
    lowest = children[0, 0]
    assert indices[offsets[lowest]:offsets[lowest+1]].tolist() == [0, 1, 2, 3]
    blocked = partition_mesh_faces(vertices, triangles, max_faces=1, min_extent=(3, 0, 0))
    np.testing.assert_array_equal(blocked[-1], np.arange(4))
    assert len(blocked[0]) == 1
    assert partition_mesh_faces(vertices, np.empty((0, 3), int))[-2].tolist() == [0]


@pytest.mark.parametrize("faces", [[[0, 0, 1]], [[0, 1, 3]], [[0, 1, -1]], [[0., 1., 2.]]])
def test_invalid_mesh_faces(faces):
    with pytest.raises(ValueError):
        partition_mesh_faces([[0, 0, 0], [1, 0, 0], [0, 1, 0]], faces)


def test_grade_rejects_2d_and_mesh_extent_guards():
    with pytest.raises(ValueError):
        PointOrthtree(np.zeros((1, 2)), graded=True)
    for extent in [-1, [1, 2], np.nan]:
        with pytest.raises(ValueError):
            partition_mesh_faces(np.empty((0, 3)), np.empty((0, 3), int), min_extent=extent)
