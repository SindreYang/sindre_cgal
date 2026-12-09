import numpy as np
import pytest

from compas_cgal.planar_polygons import polygon_boolean, repair_polygon


def square(x, y, size):
    return np.array([[x, y], [x + size, y], [x + size, y + size], [x, y + size]])


def region_area(polygons):
    def area(ring):
        return .5 * abs(np.sum(ring[:, 0] * np.roll(ring[:, 1], -1)
                              - ring[:, 1] * np.roll(ring[:, 0], -1)))
    return sum(area(outer) - sum(map(area, holes)) for outer, *holes in polygons)


@pytest.mark.parametrize(("operation", "expected"), [
    ("union", 6), ("intersection", 2), ("difference", 2), ("xor", 4),
])
def test_polygon_boolean_area(operation, expected):
    assert region_area(polygon_boolean([[square(0, 0, 2)]], [[square(1, 0, 2)]],
                                       operation=operation)) == pytest.approx(expected)


def test_difference_preserves_hole_and_accepts_reversed_input():
    result = polygon_boolean([[square(0, 0, 4)[::-1]]], [[square(1, 1, 2)]], operation="difference")
    assert len(result) == 1 and len(result[0]) == 2
    assert region_area(result) == pytest.approx(12)
    assert region_area(polygon_boolean(result, [], operation="union")) == pytest.approx(12)


def test_edge_contact_does_not_generate_area():
    result = polygon_boolean([[square(0, 0, 1)]], [[square(1, 0, 1)]], operation="intersection")
    assert result == []


def test_self_crossing_ring_repair_and_bad_boolean_input():
    bow = [[0, 0], [2, 2], [0, 2], [2, 0]]
    assert region_area(repair_polygon(bow)) == pytest.approx(2)
    with pytest.raises(ValueError, match="simple"):
        polygon_boolean([[bow]], [], operation="union")


def test_winding_rules_differ_on_twice_traced_square():
    ring = np.tile(square(0, 0, 1), (2, 1))
    assert repair_polygon(ring, rule="even_odd") == []
    assert region_area(repair_polygon(ring, rule="non_zero")) == pytest.approx(1)
