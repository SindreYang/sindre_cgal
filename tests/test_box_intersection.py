"""CGAL 批量盒重叠：边界、真值对比和稳定原始索引。"""

import numpy as np
import pytest

from compas_cgal.box_intersection import get_box_overlap_pairs


def overlap_truth(left, right=None, *, closed):
    single = right is None
    if single:
        right = left
    lo = np.maximum(left[:, None, 0, :], right[None, :, 0, :])
    hi = np.minimum(left[:, None, 1, :], right[None, :, 1, :])
    hits = np.all(lo <= hi if closed else lo < hi, axis=-1)
    return np.argwhere(np.triu(hits, 1) if single else hits).astype(np.int32)


@pytest.mark.parametrize("d", [1, 2, 3, 4])
@pytest.mark.parametrize("closed", [True, False])
@pytest.mark.parametrize("cross", [True, False])
def test_integer_grid_against_truth(d, closed, cross):
    rng = np.random.default_rng(813421)
    # 端点重复、零宽度和稠密相交；足够触发段树和扫描两条路径。
    left = np.sort(rng.integers(-4, 8, size=(115, 2, d)), axis=1)
    right = np.sort(rng.integers(-5, 9, size=(84, 2, d)), axis=1) if cross else None
    expected = overlap_truth(left, right, closed=closed)
    actual = get_box_overlap_pairs(left, right, topology="closed" if closed else "half_open")
    np.testing.assert_array_equal(actual, expected)
    assert actual.dtype == np.int32


def test_contact_duplicate_and_zero_width_box():
    boxes = np.array([
        [[0, 0], [1, 1]],
        [[1, 1], [2, 2]],
        [[0, 0], [1, 1]],
        [[0, 0], [0, 0]],
    ])
    assert get_box_overlap_pairs(boxes).tolist() == [[0, 1], [0, 2], [0, 3], [1, 2], [2, 3]]
    assert get_box_overlap_pairs(boxes, topology="half_open").tolist() == [[0, 2]]


def test_same_array_as_two_distinct_sets():
    boxes = np.array([[[0, 0], [2, 2]], [[1, 1], [3, 3]]], dtype=np.float64)
    assert get_box_overlap_pairs(boxes, boxes).tolist() == [[0, 0], [0, 1], [1, 0], [1, 1]]
    assert get_box_overlap_pairs(boxes).tolist() == [[0, 1]]


@pytest.mark.parametrize("closed", [True, False])
def test_extreme_and_adjacent_float_coords(closed):
    top = np.finfo(float).max
    previous = np.nextafter(top, 0)
    third = np.nextafter(previous, 0)
    a = np.array([
        [[0, -top], [2, -previous]],
        [[1, -previous], [2, 0]],
        [[2, third], [3, previous]],
        [[0, previous], [3, top]],
        [[2, top], [2, top]],
    ])
    # 加入分离的普通端点，确保分段时逼近 ±DBL_MAX 的接触无损。
    lo = np.arange(-32, -12, dtype=float)
    b = np.stack((np.column_stack((lo, lo)), np.column_stack((lo + 0.1, lo + 1))), axis=1)
    left = np.concatenate((a, b))
    right = np.concatenate((b, a[::-1]))
    actual = get_box_overlap_pairs(left, right, topology="closed" if closed else "half_open")
    np.testing.assert_array_equal(actual, overlap_truth(left, right, closed=closed))


def test_empty_shapes_and_immutability():
    boxes = np.array([[[0, 0], [4, 2]], [[3, 1], [4, 2]], [[1, 1], [2, 2]]], dtype=float)
    expected = boxes.copy()
    boxes.setflags(write=False)
    empty = np.empty((0, 2, 2))
    assert get_box_overlap_pairs(boxes).tolist() == [[0, 1], [0, 2]]
    for result in (get_box_overlap_pairs(empty), get_box_overlap_pairs(boxes, empty),
                   get_box_overlap_pairs(empty, boxes), get_box_overlap_pairs(boxes[:1])):
        assert result.shape == (0, 2) and result.dtype == np.int32
    np.testing.assert_array_equal(boxes, expected)


@pytest.mark.parametrize("boxes", [
    [], np.ones((1, 2, 5)), [[[1, 2], [0, 3]]], [[[0, 0], [1, np.nan]]], [[[0], [np.inf]]],
])
def test_invalid_input(boxes):
    with pytest.raises(ValueError):
        get_box_overlap_pairs(boxes)


def test_invalid_topology_and_dimension_mismatch():
    with pytest.raises(ValueError, match="topology"):
        get_box_overlap_pairs(np.empty((0, 2, 1)), topology="open")
    with pytest.raises(ValueError, match="dimensions"):
        get_box_overlap_pairs(np.empty((0, 2, 1)), np.empty((0, 2, 2)))
    with pytest.raises(ValueError, match="minimum"):
        get_box_overlap_pairs(np.empty((0, 2, 1)), [[[1], [0]]])
