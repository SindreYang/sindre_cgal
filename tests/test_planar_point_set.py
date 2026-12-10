"""动态二维闭范围查询的边界、别名、原始编号及变更回归。"""

import numpy as np
import pytest

from sindre_cgal.planar_point_set import PlanarPointSet


def triangle_truth(points, abc):
    directions = np.roll(abc, -1, axis=0)-abc
    delta = points[:, None, :]-abc
    det = directions[:, 0]*delta[:, :, 1]-directions[:, 1]*delta[:, :, 0]
    return np.flatnonzero(np.all(det >= 0, axis=1) | np.all(det <= 0, axis=1)).tolist()


@pytest.mark.parametrize("seed", [10, 17, 49])
def test_random_native_membership_against_oracle(seed):
    rng = np.random.default_rng(seed)
    points = rng.integers(-20, 21, size=(350, 2)).astype(float)
    original = points.copy()
    points.setflags(write=False)
    index = PlanarPointSet(points)
    for _ in range(30):
        corners = rng.integers(-30, 31, size=(3, 2))
        a, b = corners[1:] - corners[0]
        if a[0]*b[1] == a[1]*b[0]:
            continue
        actual = index.get_points_in_triangle(corners)
        assert actual.dtype == np.int32
        assert actual.tolist() == triangle_truth(points, corners)
        low, high = corners.min(axis=0), corners.max(axis=0)
        expected = np.flatnonzero(np.all((points >= low) & (points <= high), axis=1))
        assert index.get_points_in_box(low, high).tolist() == expected.tolist()
    np.testing.assert_array_equal(points, original)


def test_closed_boundary_duplicate_aliases_and_clockwise():
    p = [[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0.5], [0.5, 0], [0.5, 0]]
    index = PlanarPointSet(p)
    triangle = [[0, 0], [0, 1], [1, 0]]
    assert index.get_points_in_triangle(triangle).tolist() == [0, 1, 3, 4, 5, 6]
    assert index.get_points_in_triangle(triangle[::-1]).tolist() == [0, 1, 3, 4, 5, 6]
    assert index.get_points_in_box([0, 0], [1, 1]).tolist() == list(range(7))
    assert index.get_points_in_box([2, 2], [3, 3]).tolist() == []


def test_collinear_workspace_and_few_points():
    index = PlanarPointSet([[0, 0], [2, 0], [1, 0]])
    assert index.get_points_in_box([0, -1], [1, 1]).tolist() == [0, 2]
    assert index.get_points_in_triangle([[0, 0], [1, 0], [0, 1]]).tolist() == [0, 2]
    index.remove([1, 2])
    assert index.get_points_in_box([-1, -1], [1, 1]).tolist() == [0]
    index.remove([0])
    assert index.get_points_in_triangle([[0, 0], [1, 0], [0, 1]]).tolist() == []
    assert index.get_points_in_box([-1, -1], [1, 1]).tolist() == []


def test_insert_remove_stable_alias_ids():
    index = PlanarPointSet(np.empty((0, 2)))
    assert index.get_points_in_box([0, 0], [1, 1]).shape == (0,)
    assert index.insert([[0, 0], [0, 1], [0, 0], [1, 0]]).tolist() == [0, 1, 2, 3]
    index.remove([0])
    assert index.insert([[0, 0], [1, 1]]).tolist() == [4, 5]
    assert index.get_points_in_box([0, 0], [1, 1]).tolist() == [1, 2, 3, 4, 5]
    index.remove([2, 4])
    assert index.get_points_in_box([-0.1, -0.1], [0.1, 0.1]).tolist() == []
    assert index.insert([[0, 0]]).tolist() == [6]
    assert index.get_points_in_box([-0.1, -0.1], [0.1, 0.1]).tolist() == [6]


def test_random_insert_delete_and_queries():
    rng = np.random.default_rng(946)
    index = PlanarPointSet(np.empty((0, 2)))
    active = {}
    for _ in range(220):
        if active and rng.random() < 0.50:
            ids = rng.choice(list(active), size=min(len(active), 3), replace=False)
            index.remove(ids)
            for row in ids:
                del active[row]
        else:
            data = rng.integers(-10, 11, size=(4, 2)).astype(float)
            ids = index.insert(data)
            active.update(zip(map(int, ids), data))
        low, high = np.sort(rng.integers(-10, 11, size=(2, 2)), axis=0)
        if np.any(low == high):
            continue
        expected = sorted(row for row, p in active.items() if np.all(low <= p) and np.all(p <= high))
        assert index.get_points_in_box(low, high).tolist() == expected


@pytest.mark.parametrize("pts", [[], [1, 2], [[0, 1, 2]], [[0, np.nan]], [[np.inf, 0]]])
def test_invalid_point_array(pts):
    with pytest.raises(ValueError):
        PlanarPointSet(pts)


@pytest.mark.parametrize("corners", [[[0, 0], [1, 1]], [[0, 0], [1, 1], [2, 2]],
                                     [[0, 0], [1, 0], [np.nan, 0]]])
def test_invalid_triangle(corners):
    with pytest.raises(ValueError):
        PlanarPointSet([[0, 0]]).get_points_in_triangle(corners)


@pytest.mark.parametrize("lower,upper", [([0, 0], [0, 1]), ([0, 0], [-1, 1]),
                                         ([0, 0], [np.inf, 1])])
def test_invalid_rectangle(lower, upper):
    with pytest.raises(ValueError):
        PlanarPointSet([[0, 0]]).get_points_in_box(lower, upper)


def test_invalid_update_does_not_partially_change_buckets():
    index = PlanarPointSet([[0, 0], [0, 1], [1, 0]])
    for ids in ([0, 0], [0, 9], [0., 1.], [0, -1], np.array([2**63], dtype=np.uint64)):
        with pytest.raises(ValueError):
            index.remove(ids)
        assert index.get_points_in_box([0, 0], [1, 1]).tolist() == [0, 1, 2]
    with pytest.raises(ValueError):
        index.insert([[0, 1], [np.inf, 0]])
    assert index.insert([[1, 1]]).tolist() == [3]


def test_adjacent_float_distinguishes_boundary_from_outside():
    nxt = np.nextafter(1.0, 2.0)
    prv = np.nextafter(1.0, 0.0)
    index = PlanarPointSet([[1, 0], [nxt, 0], [prv, 0], [1, 1], [1, -1]])
    assert index.get_points_in_box([0, -1], [1, 1]).tolist() == [0, 2, 3, 4]
    assert index.get_points_in_triangle([[0, 0], [1, 0], [1, 1]]).tolist() == [0, 2, 3]
