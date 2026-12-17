from itertools import combinations

import numpy as np
import pytest

from sindre_cgal.planar_optimization import EmptyRectangle2
from sindre_cgal.planar_optimization import get_largest_empty_rectangle
from sindre_cgal.planar_optimization import get_maximum_inscribed_polygon


def test_dynamic_obstacle_state_and_support_points_share_one_native_query():
    box = np.array([[0, 0], [10, 4]], dtype=float)
    rectangle = EmptyRectangle2(box)
    corners, support = rectangle.get_largest_rectangle(return_support=True)
    np.testing.assert_array_equal(corners, box)
    np.testing.assert_array_equal(support, [[0, 0], [0, 0], [10, 4], [10, 4]])
    assert rectangle.get_points().shape == (0, 2)
    assert rectangle.insert([3, 1.5])
    assert not rectangle.insert([3, 1.5])  # 重复不变。
    assert not rectangle.insert([10, 2])   # 边界不存入，仍与旧静态行为一致。
    snap = rectangle.get_points()
    np.testing.assert_array_equal(snap, [[3, 1.5]])

    corners, support = rectangle.get_largest_rectangle(return_support=True)
    np.testing.assert_array_equal(corners, [[3, 0], [10, 4]])
    np.testing.assert_array_equal(support[0], [3, 1.5])
    np.testing.assert_array_equal(support[[0, 2], 0], corners[:, 0])
    np.testing.assert_array_equal(support[[1, 3], 1], corners[:, 1])

    assert rectangle.insert([1, 2])
    assert rectangle.insert([5, 2])
    np.testing.assert_array_equal(rectangle.get_points(), [[1, 2], [3, 1.5], [5, 2]])
    np.testing.assert_array_equal(snap, [[3, 1.5]])  # 先前快照独立。
    np.testing.assert_array_equal(rectangle.get_largest_rectangle(),
                                  get_largest_empty_rectangle(rectangle.get_points(), box))
    assert rectangle.remove([3, 1.5])
    assert not rectangle.remove([3, 1.5])
    assert not rectangle.remove([0, 0])
    rectangle.clear()
    assert rectangle.get_points().shape == (0, 2)
    np.testing.assert_array_equal(rectangle.get_largest_rectangle(), box)

    with pytest.raises(ValueError):
        rectangle.insert([11, 1])
    with pytest.raises(ValueError):
        rectangle.remove([np.inf, 0])
    with pytest.raises(ValueError):
        EmptyRectangle2([[2, 0], [1, 4]])


def test_native_two_vertex_perimeter_maximizes_pairwise_distance():
    points = np.array([[0, 0], [7, 1], [4, 4], [1, 3], [2, 1], [0, 0]])
    ids = get_maximum_inscribed_polygon(points, 2, objective="perimeter")
    assert ids.shape == (2,)
    p, q = points[ids]
    assert np.sum((p - q) ** 2) == max(np.sum((p - q) ** 2) for p, q in combinations(points, 2))
    assert 5 not in ids  # 重复顶点使用首次出现行号。
    ids = get_maximum_inscribed_polygon([[1, 0], [2, 0], [4, 0], [4, 0]], 2, objective="perimeter")
    assert set(ids) == {0, 2}
    with pytest.raises(ValueError):
        get_maximum_inscribed_polygon(points, 2, objective="area")
    with pytest.raises(ValueError):
        get_maximum_inscribed_polygon([[1, 2]], 2, objective="perimeter")
