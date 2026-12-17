import numpy as np
import pytest

from sindre_cgal.point_geometry import convex_hull_indices
from sindre_cgal.point_geometry import get_convex_hull_chain
from sindre_cgal.point_geometry import get_convex_hull_graham_scan
from sindre_cgal.point_geometry import get_convex_hull_jarvis_arc
from sindre_cgal.point_geometry import get_planar_extreme_indices
from sindre_cgal.point_geometry import is_strongly_convex_polygon


SQUARE = np.array([[0., 0.], [2., 0.], [2., 2.], [0., 2.], [1., 1.], [0., 0.]])


@pytest.mark.parametrize("method", ["bykat", "akl_toussaint", "graham_andrew", "jarvis", "eddy"])
def test_explicit_hulls_preserve_first_duplicate_index(method):
    ids = convex_hull_indices(SQUARE, method=method)
    assert set(ids) == set(convex_hull_indices(SQUARE)) == {0, 1, 2, 3}
    assert ids.dtype == np.int32
    assert is_strongly_convex_polygon(SQUARE[ids])
    assert convex_hull_indices(np.empty((0, 2)), method=method).shape == (0,)
    assert set(convex_hull_indices([[2, 0], [1, 0], [0, 0], [0, 0]], method=method)) == {0, 2}


@pytest.mark.parametrize("invalid", [
    [[0, 0], [2, 2], [0, 2], [2, 0]],
    [[0, 0], [2, 0], [1, 0]],
    [[0, 0], [2, 0], [2, 2], [1, 0]],
    [[0, 0], [2, 0], [0, 0]],
])
def test_melkman_checks_simple_ordered_open_polyline(invalid):
    assert set(convex_hull_indices(SQUARE[:5], method="melkman")) == {0, 1, 2, 3}
    assert set(convex_hull_indices([[0, 0], [1, 0], [2, 0]], method="melkman")) == {0, 2}
    with pytest.raises(ValueError, match="Melkman"):
        convex_hull_indices(invalid, method="melkman")


def test_chain_and_jarvis_distinguish_endpoints_and_arcs():
    np.testing.assert_array_equal(get_convex_hull_chain(SQUARE), [0, 1])
    np.testing.assert_array_equal(get_convex_hull_chain(SQUARE, upper=True), [2, 3])
    np.testing.assert_array_equal(get_convex_hull_jarvis_arc(SQUARE, 1, 0), [1, 2, 3])
    np.testing.assert_array_equal(get_convex_hull_jarvis_arc(SQUARE, 3, 3), [3, 0, 1, 2])
    with pytest.raises(ValueError, match="extreme"):
        get_convex_hull_jarvis_arc(SQUARE, 4, 0)
    with pytest.raises(ValueError):
        get_convex_hull_jarvis_arc(SQUARE, 2**35, 0)


def test_ordered_graham_scan_directions_and_convexity():
    p = SQUARE[[0, 3, 4, 1, 2]]
    np.testing.assert_array_equal(get_convex_hull_graham_scan(p), [0, 3])
    np.testing.assert_array_equal(get_convex_hull_graham_scan(p[::-1]), [0, 3])
    np.testing.assert_array_equal(get_planar_extreme_indices(SQUARE), [2, 0, 0, 2])
    assert is_strongly_convex_polygon(SQUARE[:4])
    assert not is_strongly_convex_polygon(SQUARE[:4], clockwise=True)
    assert is_strongly_convex_polygon(SQUARE[:4][::-1], clockwise=True)
    assert not is_strongly_convex_polygon([[0, 0], [1, 0], [2, 0], [2, 2], [0, 2]])
    with pytest.raises(ValueError, match="order"):
        get_convex_hull_graham_scan(SQUARE[:4])
    with pytest.raises(ValueError):
        get_planar_extreme_indices(np.empty((0, 2)))


def test_legacy_and_input_validation():
    assert convex_hull_indices(SQUARE, method="auto").tolist() == convex_hull_indices(SQUARE).tolist()
    with pytest.raises(ValueError):
        convex_hull_indices(np.zeros((4, 3)), method="jarvis")
    with pytest.raises(ValueError):
        convex_hull_indices([[np.inf, 0], [0, 0]], method="eddy")
    with pytest.raises(ValueError):
        convex_hull_indices(SQUARE, method="unknown")

@pytest.mark.parametrize("method", ["bykat", "akl_toussaint", "graham_andrew", "jarvis", "eddy"])
@pytest.mark.parametrize("order", [np.arange(8), np.array([7, 5, 6, 2, 3, 1, 4, 0])])
def test_hull_keeps_a_single_ulp_extreme_at_large_offset(method, order):
    # 外突、内缩各仅一个可表示间隔；须保留真正外突行，不能按容差吞掉。
    base = float(2**40)
    top = base + 2.
    above = np.nextafter(top, np.inf)
    below = np.nextafter(top, -np.inf)
    p = np.array([[base, base], [top, base], [top, top], [base, top],
                  [base + 1., above], [base + 1., below], [base + 1., top], [base + 1., above]])
    ordered = p[order]
    ids = convex_hull_indices(ordered, method=method)
    expected = {tuple(x) for x in p[:5]}
    assert {tuple(x) for x in ordered[ids]} == expected
    for i in ids:
        assert i == np.flatnonzero(np.all(ordered == ordered[i], axis=1))[0]
    # 在小坐标中独立检查绕序，避免大平移在鞋带公式中放大消差。
    polygon = ordered[ids] - base
    following = np.roll(polygon, -1, axis=0)
    assert np.sum(polygon[:, 0]*following[:, 1] - polygon[:, 1]*following[:, 0]) > 0


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("reflect", [False, True])
def test_melkman_retains_open_nonconvex_polyline_geometry(reverse, reflect):
    rows = np.array([[0., 0.], [5., 0.], [5., 3.], [3., 2.], [2., 4.], [0., 3.]])
    if reflect:
        rows[:, 0] *= -1.
    keep = rows[[0, 1, 2, 4, 5]]
    rows = rows[::-1].copy() if reverse else rows
    ids = convex_hull_indices(rows, method="melkman")
    assert {tuple(x) for x in rows[ids]} == {tuple(x) for x in keep}
    assert is_strongly_convex_polygon(rows[ids])


@pytest.mark.parametrize("rows", [
    [[0, 0], [1, 0]],
    [[0, 0], [2, 0], [2, 1], [0, 1], [0, 0]],
    [[0, 0], [2, 0], [2, 1], [2, 0], [0, 1]],
])
def test_strict_convexity_rejects_rank_and_duplicate_boundaries(rows):
    assert not is_strongly_convex_polygon(rows)
    assert not is_strongly_convex_polygon(rows[::-1], clockwise=True)
