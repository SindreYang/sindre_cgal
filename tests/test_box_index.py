"""分层线段树的点反查、维度、边界和原始编号回归。"""

import numpy as np
import pytest

from sindre_cgal.box_index import BoxIndex


def unpack(index, points):
    offsets, ids = index.get_containing(points)
    assert offsets.dtype == ids.dtype == np.int32
    assert offsets.shape == (len(points) + 1,)
    assert offsets[0] == 0 and offsets[-1] == len(ids)
    assert np.all(offsets[:-1] <= offsets[1:])
    return [ids[i:j].tolist() for i, j in zip(offsets[:-1], offsets[1:])]


def reference(boxes, points, closed):
    lo, hi = boxes[:, 0], boxes[:, 1]
    return [np.flatnonzero(np.all((lo <= p)&((p <= hi) if closed else (p < hi)), axis=1)).tolist()
            for p in points]


@pytest.mark.parametrize("dim", [2, 3, 4])
@pytest.mark.parametrize("closed", [True, False])
def test_repeated_stabbing_against_oracle(dim, closed):
    rng = np.random.default_rng(87 + dim)
    boxes = np.sort(rng.integers(-7, 8, size=(210, 2, dim)), axis=1).astype(float)
    points = np.concatenate((rng.integers(-8, 9, size=(360, dim)) / 2,
                             boxes[:90, 0], boxes[110:175, 1]))
    copy = boxes.copy()
    boxes.setflags(write=False)
    index = BoxIndex(boxes, topology="closed" if closed else "half_open")
    assert unpack(index, points) == reference(boxes, points, closed)
    assert unpack(index, points[::-1]) == reference(boxes, points[::-1], closed)
    np.testing.assert_array_equal(boxes, copy)


@pytest.mark.parametrize("dim", [2, 3, 4])
def test_coincident_zero_width_and_touching_faces(dim):
    boxes = np.array([
        [[0]*dim, [1]*dim],
        [[1]*dim, [2]*dim],
        [[1]*dim, [2]*dim],
        [[1]*dim, [1]*dim],
        [[0]+[1]*(dim-1), [2]+[1]*(dim-1)],
    ])
    pts = np.array([[0]*dim, [0.5]*dim, [1]*dim, [2]*dim, [3]*dim], dtype=float)
    assert unpack(BoxIndex(boxes), pts) == [[0], [0], [0, 1, 2, 3, 4], [1, 2], []]
    assert unpack(BoxIndex(boxes, topology="half_open"), pts) == [[0], [0], [1, 2], [], []]


def test_extreme_floating_point_order_has_no_epsilon_or_overflow():
    high = np.finfo(float).max
    prev = np.nextafter(high, 0)
    adjacent = np.nextafter(1.0, 2.0)
    boxes = np.array([
        [[-high, 0], [-prev, 1]],
        [[-prev, 0], [0, 1]],
        [[1, 0], [adjacent, 1]],
        [[adjacent, 0], [adjacent, 1]],
        [[prev, 0], [high, 1]],
    ])
    pts = np.array([[-high, 1], [-prev, 1], [1, 0], [adjacent, 0], [prev, 0], [high, 0]])
    for closed, topology in [(True, "closed"), (False, "half_open")]:
        assert unpack(BoxIndex(boxes, topology=topology), pts) == reference(boxes, pts, closed)


def test_empty_index_or_queries():
    assert unpack(BoxIndex(np.empty((0, 2, 3))), [[0, 1, 2], [3, 4, 5]]) == [[], []]
    empty_offsets, empty_ids = BoxIndex(np.empty((0, 2, 2))).get_containing(np.empty((0, 2)))
    assert empty_offsets.tolist() == [0] and empty_ids.shape == (0,)
    assert unpack(BoxIndex([[[1, 0], [1, 1]]], topology="half_open"), [[1, 0], [1, 1]]) == [[], []]


@pytest.mark.parametrize("boxes", [
    [], np.empty((0, 2, 5)), [[[0, 1], [0, 0]]], [[[0, np.nan], [1, 1]]], [[[0, 0], [1, np.inf]]],
])
def test_bad_index_boxes(boxes):
    with pytest.raises(ValueError):
        BoxIndex(boxes)


@pytest.mark.parametrize("points", [[0, 0], [[0, 1, 2]], [[np.nan, 0]], [[0, np.inf]]])
def test_bad_query_points(points):
    with pytest.raises(ValueError):
        BoxIndex([[[0, 0], [1, 1]]]).get_containing(points)
