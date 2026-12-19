import numpy as np
import pytest

from sindre_cgal.planar_polygons import polygon_boolean, polygon_point_relation


def rectangle(x0, y0, x1, y1):
    return np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], dtype=float)


def test_matches_native_polygon_set_2_oriented_side():
    # 固定 CGAL 6.2.1 独立 Polygon_set_2 对照：带孔区域与相邻矩形的并集。
    polygons = [[rectangle(0, 0, 4, 4)[::-1], rectangle(1, 1, 3, 3)],
                [rectangle(4, 0, 5, 4)]]
    queries = [[.5, .5], [2, 2], [1, 2], [4, 2], [5, 2], [5, 4], [-1, 0]]
    np.testing.assert_array_equal(polygon_point_relation(polygons, queries),
                                  [1, -1, 0, 1, 0, 0, -1])


def test_exact_boundary_without_tolerance_and_empty_sets():
    rect = rectangle(0, 0, 1, 1)
    points = [[np.nextafter(1., 0.), .5], [1., .5], [np.nextafter(1., 2.), .5]]
    result = polygon_point_relation([[rect]], points)
    assert result.shape == (3,) and np.issubdtype(result.dtype, np.integer)
    np.testing.assert_array_equal(result, [1, 0, -1])
    np.testing.assert_array_equal(polygon_point_relation([], points), [-1, -1, -1])
    assert polygon_point_relation([[rect]], np.empty((0, 2))).shape == (0,)


def test_reuses_regular_boolean_output_without_filling_holes():
    polys = polygon_boolean([[rectangle(0, 0, 4, 4)]], [[rectangle(1, 1, 3, 3)]],
                            operation="difference")
    np.testing.assert_array_equal(polygon_point_relation(polys, [[0, 2], [2, 2], [3.5, 2]]),
                                  [0, -1, 1])


@pytest.mark.parametrize("points", [[0, 1], [[0, 1, 0]], [[np.nan, 0]], [[0, np.inf]]])
def test_rejects_bad_queries(points):
    with pytest.raises(ValueError, match="finite Nx2 query"):
        polygon_point_relation([], points)


def test_reuses_polygon_validity_checks():
    bow = [[0, 0], [2, 2], [0, 2], [2, 0]]
    with pytest.raises(ValueError, match="simple"):
        polygon_point_relation([[bow]], [[0, 0]])
