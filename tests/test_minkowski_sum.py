"""验证 Minkowski 和不被退化为凸包、偏移或只返回外环。"""
import numpy as np
import pytest

from sindre_cgal.planar_polygons import minkowski_sum, polygon_boolean


def rectangle(x0, y0, x1, y1):
    return np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]])


def signed_area(ring):
    q = np.roll(ring, -1, axis=0)
    return np.sum(ring[:, 0] * q[:, 1] - ring[:, 1] * q[:, 0]) / 2


def test_exact_rectangle_sum():
    [[outer]] = minkowski_sum([rectangle(0, 0, 3, 1)[::-1]], [rectangle(-2, 1, 0, 5)])
    np.testing.assert_equal(outer.min(axis=0), [-2, 1])
    np.testing.assert_equal(outer.max(axis=0), [3, 6])
    assert signed_area(outer) == pytest.approx(25)


def test_hole_is_preserved_or_filled_by_sum():
    region = [rectangle(0, 0, 10, 10), rectangle(2, 2, 8, 8)]
    [[outer, hole]] = minkowski_sum(region, [rectangle(0, 0, 1, 1)])
    assert signed_area(outer) == pytest.approx(121)
    assert signed_area(hole) == pytest.approx(-25)
    np.testing.assert_equal(hole.min(axis=0), [3, 3])
    np.testing.assert_equal(hole.max(axis=0), [8, 8])
    [[outer_only]] = minkowski_sum([rectangle(0, 0, 6, 6)], region)
    assert signed_area(outer_only) == pytest.approx(256)


def test_concave_result_is_not_convexified():
    concave = np.array([[0, 0], [8, 0], [8, 2], [2, 2], [2, 8], [0, 8]])
    [[outer]] = minkowski_sum([concave], [rectangle(0, 0, 1, 1)])
    assert len(outer) >= 6
    assert signed_area(outer) == pytest.approx(45)


@pytest.mark.parametrize("left", [[], [rectangle(0, 0, 3, 3)[[0, 2, 1, 3]]],
                                  [rectangle(0, 0, 3, 3), rectangle(4, 4, 5, 5)]])
def test_rejects_invalid_region(left):
    with pytest.raises(ValueError):
        minkowski_sum(left, [rectangle(0, 0, 1, 1)])


@pytest.mark.parametrize("reverse", [False, True])
def test_full_convolution_matches_reduced_for_concave_operands(reverse):
    a = [[0, 0], [4, 0], [4, 1], [1, 1], [1, 4], [0, 4]]
    b = [[0, 0], [2, 0], [2, 3], [1, 3], [1, 1], [0, 1]]
    if reverse:
        a, b = a[::-1], b[::-1]
    full = minkowski_sum([a], [b], method="full_convolution")
    reduced = minkowski_sum([a], [b], method="reduced_convolution")
    assert len(full) == 1
    assert polygon_boolean(full, reduced, operation="xor") == []


@pytest.mark.parametrize("swap", [False, True])
def test_full_convolution_rejects_holes_but_preserves_default(swap):
    outer = rectangle(0, 0, 10, 10)
    hole = rectangle(2, 2, 8, 8)
    a, b = [outer, hole], [rectangle(0, 0, 1, 1)]
    if swap:
        a, b = b, a
    assert len(minkowski_sum(a, b)[0]) == 2
    with pytest.raises(ValueError, match="without holes"):
        minkowski_sum(a, b, method="full_convolution")


def test_minkowski_sum_rejects_unknown_method():
    a = [rectangle(0, 0, 1, 1)]
    with pytest.raises(ValueError, match="Unknown Minkowski sum method"):
        minkowski_sum(a, a, method="bad")
