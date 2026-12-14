"""CGAL Polygon_2 闭环属性、精确边界及异常输入。"""

import numpy as np
import pytest

from sindre_cgal.polygon_queries import (
    PolygonProperties,
    classify_points_in_polygon,
    get_convex_hull_indices_2,
    get_polygon_properties,
)


SQUARE = np.asarray([[0, 0], [2, 0], [2, 3], [0, 3]], dtype=float)
CONCAVE = np.asarray([[0, 0], [3, 0], [3, 1], [1, 1], [1, 3], [0, 3]], dtype=float)


@pytest.mark.parametrize("reversed_", [False, True])
def test_exact_area_orientation_and_convexity(reversed_):
    square = SQUARE[::-1] if reversed_ else SQUARE
    l_shape = CONCAVE[::-1] if reversed_ else CONCAVE
    direction = -1 if reversed_ else 1
    assert get_polygon_properties(square) == PolygonProperties(True, True, 6.*direction, direction)
    assert get_polygon_properties(l_shape) == PolygonProperties(True, False, 5.*direction, direction)


@pytest.mark.parametrize("reversed_", [False, True])
def test_concave_boundary_interior_and_collinear_extension(reversed_):
    ring = CONCAVE[::-1] if reversed_ else CONCAVE
    queries = np.asarray([[0,0], [3,.5], [1,2], [1.5,1.5], [-1,0], [2,1],
                          [2,.5], [.5,2], [4,2]])
    actual = classify_points_in_polygon(ring,queries)
    np.testing.assert_array_equal(actual,[0,0,0,-1,-1,0,1,1,-1])
    assert actual.dtype == np.int32


def test_exact_boundary_not_fattened_by_tolerance():
    q=np.asarray([[1, np.nextafter(3.,0.)], [1,3.], [1,np.nextafter(3.,np.inf)]])
    np.testing.assert_array_equal(classify_points_in_polygon(SQUARE,q),[1,0,-1])
    v=SQUARE+float(2**52)
    assert get_polygon_properties(v).signed_area==6.
    np.testing.assert_array_equal(classify_points_in_polygon(v,[[2**52+1,2**52+1]]),[1])


@pytest.mark.parametrize("ring", [
    [[0,0], [3,2], [0,3], [3,0]],     # 交叉（鞋带有向和并非零）
    [[0,0], [2,0], [1,0], [0,2]],     # 边沿同一区间回折
    [[0,0], [2,0], [2,2], [0,0], [0,2]],  # 非相邻顶点重复
])
def test_non_simple_ring_has_no_area_or_stable_side(ring):
    assert get_polygon_properties(ring)==PolygonProperties(False,False,None,None)
    with pytest.raises(ValueError,match="simple"):
        classify_points_in_polygon(ring,[[1,0]])


def test_closed_input_normalization_and_empty_queries():
    ring=np.vstack((CONCAVE[:2],CONCAVE[1:],[CONCAVE[0]]))
    assert get_polygon_properties(ring)==get_polygon_properties(CONCAVE)
    assert classify_points_in_polygon(ring,np.empty((0,2))).shape==(0,)
    np.testing.assert_array_equal(classify_points_in_polygon(ring,[[.5,.5]]),[1])


@pytest.mark.parametrize("ring", [
    np.empty((0,2)), [[0,0],[1,1]], [[0,0],[0,0],[1,1]], [[0,0],[1,0],[0,np.nan]],
    [[0,0,0],[1,0,0],[0,1,0]], [[1j,0],[1,0],[0,1]],
])
def test_invalid_or_collapsed_rings(ring):
    with pytest.raises(ValueError):
        get_polygon_properties(ring)


@pytest.mark.parametrize("query", [[[1,np.inf]], [0,0], [[0,0,0]], [[0,1j]]])
def test_invalid_query_rows(query):
    with pytest.raises(ValueError):
        classify_points_in_polygon(SQUARE,query)


@pytest.mark.parametrize("scale", [1e180,1e-180])
def test_unrepresentable_area_is_not_silently_zero_or_inf(scale):
    with pytest.raises(OverflowError):
        get_polygon_properties(SQUARE*scale)
    # 侧分类使用精确谓词，不受面积不能转成普通 float64 的影响。
    np.testing.assert_array_equal(classify_points_in_polygon(SQUARE*scale,[[scale,scale]]),[1])


def test_hull_source_ids_and_ccw_order():
    points = [[1, 1], [2, 0], [0, 0], [2, 3], [1, 0], [0, 3], [0, 0]]
    np.testing.assert_array_equal(get_convex_hull_indices_2(points), [2, 1, 3, 5])


@pytest.mark.parametrize("points, expected", [
    (np.empty((0, 2)), []),
    ([[1, 2], [1, 2]], [0]),
    ([[2, 4], [0, 0], [1, 2], [0, 0]], [1, 0]),
])
def test_hull_degenerate(points, expected):
    np.testing.assert_array_equal(get_convex_hull_indices_2(points), expected)


@pytest.mark.parametrize("points", [[[1, 2, 3]], [[0, np.nan]], [[0, 1j]]])
def test_hull_rejects_invalid_points(points):
    with pytest.raises(ValueError):
        get_convex_hull_indices_2(points)



@pytest.mark.parametrize("clockwise", [False, True])
def test_oriented_side_native_polygon_example(clockwise):
    # CGAL 6.2.1 Polygon/examples/Polygon/polygon_algorithms.cpp 的原坐标。
    ring = np.array([[0, 0], [5.1, 0], [1, 1], [.5, 6]])
    query = [[.5, .5], [1.5, 2.5], [2.5, 0], [0, 0]]
    loop = ring[::-1] if clockwise else ring
    bounded = classify_points_in_polygon(loop, query)
    np.testing.assert_array_equal(bounded, [1, -1, 0, 0])
    np.testing.assert_array_equal(classify_points_in_polygon(loop, query, classification="bounded"), bounded)
    oriented = classify_points_in_polygon(loop, query, classification="oriented")
    np.testing.assert_array_equal(oriented, (-1 if clockwise else 1) * bounded)
    assert oriented.dtype == np.int32


def test_oriented_side_exact_boundary_at_large_translation():
    ring = SQUARE + float(2**52)
    query = [[2**52 + 1, 2**52 + 2], [2**52 + 1, 2**52 + 3], [2**52 + 1, 2**52 + 4]]
    np.testing.assert_array_equal(
        classify_points_in_polygon(ring[::-1], query, classification="oriented"), [-1, 0, 1]
    )


def test_oriented_side_rejects_nonsimple_ring_and_invalid_mode():
    with pytest.raises(ValueError, match="simple"):
        classify_points_in_polygon([[0, 0], [2, 2], [2, 0], [0, 2]], [[1, 1]], classification="oriented")
    with pytest.raises(ValueError, match="classification"):
        classify_points_in_polygon(SQUARE, [[1, 1]], classification="winding")


def test_old_native_classify_arity_keeps_bounded_side():
    from sindre_cgal._polygon_queries import classify

    np.testing.assert_array_equal(classify(SQUARE[::-1].copy(), np.array([[1.0, 1.0]])), [1])
