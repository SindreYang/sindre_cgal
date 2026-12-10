"""区间跳表精确端点、重复和原始行号回归。"""

import numpy as np
import pytest

from sindre_cgal.interval_index import IntervalIndex


def unpack(index, points):
    offsets, ids = index.get_containing(points)
    assert offsets.dtype == ids.dtype == np.int32
    assert offsets.shape == (len(points) + 1,)
    assert offsets[0] == 0 and offsets[-1] == len(ids)
    assert np.all(offsets[:-1] <= offsets[1:])
    return [ids[a:b].tolist() for a, b in zip(offsets[:-1], offsets[1:])]


def truth(intervals, flags, queries):
    left, right = intervals.T
    lb, rb = np.broadcast_to(flags, intervals.shape).T
    result = []
    for q in queries:
        mask = ((q > left) | ((q == left) & lb)) & ((q < right) | ((q == right) & rb))
        result.append(np.flatnonzero(mask).tolist())
    return result


@pytest.mark.parametrize("closed,left,right", [
    ((True, True), True, True),
    ((False, True), False, True),
    ((True, False), True, False),
    ((False, False), False, False),
])
def test_boundary_and_singleton(closed, left, right):
    intervals = [[1, 2], [1, 1], [2, 2]]
    index = IntervalIndex(intervals, closed=closed)
    assert unpack(index, [0, 1, 1.5, 2, 3]) == [
        [],
        ([0] if left else []) + ([1] if left and right else []),
        [0],
        ([0] if right else []) + ([2] if left and right else []),
        [],
    ]


def test_duplicates_original_ids_and_repeated_queries():
    intervals = np.array([[5, 7], [1, 2], [5, 7], [5, 5], [7, 8]], dtype=float)
    closed = np.array([[1, 1], [1, 1], [0, 1], [1, 0], [1, 0]], dtype=bool)
    original = intervals.copy()
    intervals.setflags(write=False)
    index = IntervalIndex(intervals, closed=closed)
    q = [4, 5, 5.5, 6, 7, 8]
    expect = [[], [0], [0, 2], [0, 2], [0, 2, 4], []]
    assert unpack(index, q) == expect
    assert unpack(index, q[::-1]) == expect[::-1]
    np.testing.assert_array_equal(intervals, original)


@pytest.mark.parametrize("seed", list(range(5)))
def test_random_mixed_intervals_against_truth(seed):
    rng = np.random.default_rng(seed)
    intervals = np.sort(rng.integers(-70, 71, size=(560, 2)), axis=1).astype(float)
    flags = rng.integers(0, 2, size=intervals.shape).astype(bool)
    points = np.concatenate((np.arange(-71, 72, dtype=float) / 2,
                             np.arange(-75, 76), rng.normal(size=60)))
    index = IntervalIndex(intervals, closed=flags)
    assert unpack(index, points) == truth(intervals, flags, points)


def test_float64_endpoints_without_numeric_perturbation():
    top = np.finfo(float).max
    b = np.nextafter(1.0, 2.0)
    c = np.nextafter(b, 2.0)
    intervals = np.array([[-top, top], [1, b], [b, c], [b, b], [top, top]])
    flags = np.array([[False, False], [False, False], [True, False], [True, True], [True, True]])
    points = np.array([-top, -1, 1, b, c, top])
    assert unpack(IntervalIndex(intervals, closed=flags), points) == truth(intervals, flags, points)


def test_empty_index_and_queries():
    empty = IntervalIndex(np.empty((0, 2)))
    assert unpack(empty, [0, 1]) == [[], []]
    assert unpack(empty, []) == []
    assert unpack(IntervalIndex([[0, 1]]), []) == []


@pytest.mark.parametrize("intervals", [[], [[0, 1, 4]], [[2, 1]], [[0, np.nan]], [[-np.inf, 0]]])
def test_invalid_intervals(intervals):
    with pytest.raises(ValueError):
        IntervalIndex(intervals)


@pytest.mark.parametrize("closed", [True, [1, 1], [True], [[True, True], [False, False]]])
def test_invalid_closure_flags(closed):
    with pytest.raises(ValueError):
        IntervalIndex([[0, 1]], closed=closed)


@pytest.mark.parametrize("points", [0, [[0]], [np.nan], [np.inf]])
def test_invalid_queries(points):
    with pytest.raises(ValueError):
        IntervalIndex([[0, 1]]).get_containing(points)


def test_identical_geometries_through_marker_updates():
    rng = np.random.default_rng(141)
    originals = np.sort(rng.integers(-16, 32, size=(48, 2)), axis=1).astype(float)
    prototype_flags = rng.integers(0, 2, size=originals.shape).astype(bool)
    ids = rng.integers(0, len(originals), size=390)
    intervals, flags = originals[ids], prototype_flags[ids]
    points = np.arange(-34, 66) * 0.5
    assert unpack(IntervalIndex(intervals, closed=flags), points) == truth(intervals, flags, points)


def test_insert_remove_keep_stable_ids():
    index = IntervalIndex([[0, 3], [0, 3], [1, 2], [3, 3]],
                          closed=[[True, True], [True, True], [True, False], [False, True]])
    assert unpack(index, [0, 1, 2, 3]) == [[0, 1], [0, 1, 2], [0, 1], [0, 1]]
    index.remove([1, 3])  # 一个重复几何，一个空区间。
    assert unpack(index, [0, 1, 2, 3]) == [[0], [0, 2], [0], [0]]
    assert index.insert([[1, 1], [2, 3]]).tolist() == [4, 5]
    assert unpack(index, [0, 1, 2, 3]) == [[0], [0, 2, 4], [0, 5], [0, 5]]
    index.remove([0, 2, 4, 5])
    assert unpack(index, [0, 1, 2, 3]) == [[], [], [], []]
    assert index.insert([[1, 1]]).tolist() == [6]
    assert unpack(index, [1]) == [[6]]


def test_bad_update_has_no_partial_effect():
    index = IntervalIndex([[0, 2], [1, 3]])
    for ids in ([0, 90], [1, 1], [0.0], [[0]], np.array([2**63], dtype=np.uint64)):
        with pytest.raises(ValueError):
            index.remove(ids)
        assert unpack(index, [1.5]) == [[0, 1]]
    with pytest.raises(ValueError):
        index.insert([[1, 2], [3, 1]])
    assert unpack(index, [1.5]) == [[0, 1]]
    assert index.insert([[1, 2]]).tolist() == [2]


def test_random_dynamic_update_against_truth():
    rng = np.random.default_rng(15664)
    index = IntervalIndex(np.empty((0, 2)))
    active = {}
    for _ in range(220):
        if active and rng.random() < 0.54:
            remove = rng.choice(list(active), size=min(len(active), 3), replace=False)
            index.remove(remove)
            for row in remove:
                del active[row]
        else:
            bounds = np.sort(rng.integers(-10, 11, size=(3, 2)), axis=1).astype(float)
            flags = rng.integers(0, 2, size=(3, 2)).astype(bool)
            ids = index.insert(bounds, closed=flags)
            for row, (low, high), (lb, rb) in zip(ids, bounds, flags):
                active[row] = (low, high, lb, rb)
        q = rng.integers(-11, 12, size=8) * 0.5
        expected = [
            sorted(row for row, (low, high, lb, rb) in active.items()
                   if (x > low or (x == low and lb)) and (x < high or (x == high and rb)))
            for x in q
        ]
        assert unpack(index, q) == expected
