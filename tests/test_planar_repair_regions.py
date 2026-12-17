"""多轮廓精确奇偶修复与现有单环行为。"""
import numpy as np
import pytest

from sindre_cgal.planar_polygons import repair_polygon, repair_polygon_regions


def square(x, y, size):
    return np.array([[x, y], [x + size, y], [x + size, y + size], [x, y + size]], dtype=float)


def signed_area(ring):
    return .5 * np.sum(ring[:, 0] * np.roll(ring[:, 1], -1)
                       - ring[:, 1] * np.roll(ring[:, 0], -1))


def assert_regions(result, count, holes, area):
    assert len(result) == count
    assert sum(len(component) - 1 for component in result) == holes
    for outer, *inner in result:
        assert signed_area(outer) > 0
        assert all(signed_area(hole) < 0 for hole in inner)
        for ring in [outer, *inner]:
            assert ring.dtype == np.float64
            assert np.isfinite(ring).all()
            assert not np.array_equal(ring[0], ring[-1])
    assert sum(signed_area(ring) for component in result for ring in component) == pytest.approx(area)


@pytest.mark.parametrize(("polygons", "count", "holes", "area"), [
    ([], 0, 0, 0),
    ([[square(0, 0, 2)], [square(1, 0, 2)]], 2, 0, 4),
    ([[square(0, 0, 1)], [square(0, 0, 1)[::-1]]], 0, 0, 0),
    ([[square(0, 0, 1)], [square(1, 0, 1)]], 1, 0, 2),
    ([[square(0, 0, 1)], [square(3, 0, 1)]], 2, 0, 2),
    ([[square(0, 0, 4)[::-1], square(1, 1, 2)], [square(7, 0, 1)]], 2, 1, 13),
    ([[square(0, 0, 4), square(0, 1, 2)]], 1, 0, 12),
    ([[square(0, 0, 2), square(1, 1, 2)]], 2, 0, 6),
    ([[[[0, 0], [2, 2], [0, 2], [2, 0]]], [square(7, 0, 1)]], 3, 0, 3),
    ([[np.tile(square(0, 0, 1), (2, 1))]], 0, 0, 0),
])
def test_grouped_even_odd_areas(polygons, count, holes, area):
    assert_regions(repair_polygon_regions(polygons), count, holes, area)


@pytest.mark.parametrize("polygons", [
    [[]], [[np.zeros((3, 3))]], [[[[0, 0], [1, 0], [float("nan"), 1]]]],
    [[[[0, 0], [0, 0], [0, 0]]]],
])
def test_invalid_structure(polygons):
    with pytest.raises(ValueError):
        repair_polygon_regions(polygons)


def test_single_ring_rules_unchanged():
    twice = np.tile(square(0, 0, 1), (2, 1))
    assert repair_polygon(twice) == []
    assert_regions(repair_polygon(twice, rule="non_zero"), 1, 0, 1)


def test_official_crossing_polygons_fixture():
    # CGAL 6.2.1 Polygon_repair/test/Polygon_repair/data/{in,ref}/crossing-polygons.wkt
    horizontal = [[0, 1], [3, 1], [3, 2], [0, 2], [0, 1]]
    vertical = [[1, 0], [2, 0], [2, 3], [1, 3], [1, 0]]
    result = repair_polygon_regions([[horizontal], [vertical]])
    assert_regions(result, 4, 0, 4)
    expected_boxes = [(0, 1, 1, 2), (1, 0, 2, 1), (1, 2, 2, 3), (2, 1, 3, 2)]
    assert sorted((*ring.min(axis=0), *ring.max(axis=0)) for ring, in result) == expected_boxes
    for ring, in result:
        assert len(ring) == 4 and signed_area(ring) == 1


def test_single_region_even_odd_and_nonzero_respect_signed_holes():
    from sindre_cgal.planar_polygons import repair_polygon_region

    exterior, hole = square(0, 0, 4), square(1, 1, 2)
    assert_regions(repair_polygon_region([exterior, hole]), 1, 1, 12)
    assert_regions(repair_polygon_region([exterior, hole[::-1]], rule="non_zero"), 1, 1, 12)
    assert_regions(repair_polygon_region([exterior, hole], rule="non_zero"), 1, 0, 16)
    assert repair_polygon_region([[[0, 0], [1, 0], [2, 0]]], rule="non_zero") == []
    bow = [[0, 0], [2, 2], [0, 2], [2, 0]]
    assert_regions(repair_polygon_region([bow], rule="non_zero"), 2, 0, 2)


def test_multipolygon_nonzero_overlap_and_native_input_guard():
    a, b = square(0, 0, 2), square(1, 0, 2)
    assert_regions(repair_polygon_regions([[a], [b]], rule="non_zero"), 1, 0, 6)
    assert_regions(repair_polygon_regions([[a], [b]]), 2, 0, 4)
    assert repair_polygon_regions([], rule="non_zero") == []
    with pytest.raises(ValueError, match="counterclockwise"):
        repair_polygon_regions([[a[::-1]]], rule="non_zero")
    with pytest.raises(ValueError, match="clockwise"):
        repair_polygon_regions([[a, square(0.5, 0.5, 1)]], rule="non_zero")
    with pytest.raises(ValueError, match="valid polygon"):
        repair_polygon_regions([[a, square(3, 3, 1)[::-1]]], rule="non_zero")
