import numpy as np
import pytest

from sindre_cgal.circular_intersections import (
    intersect_circles,
    intersect_circular_arcs,
    intersect_line_circle,
)


def test_two_circles_secant_and_tangent_multiplicity():
    points, multiplicities, same = intersect_circles([0, 0, 1], [1, 0, 1])
    np.testing.assert_allclose(points, [[.5, -np.sqrt(.75)], [.5, np.sqrt(.75)]])
    np.testing.assert_array_equal(multiplicities, [1, 1])
    assert not same
    for circle_a, circle_b, x in [([0, 0, 1], [2, 0, 1], 1), ([0, 0, 3], [2, 0, 1], 3)]:
        p, m, same = intersect_circles(circle_a, circle_b)
        np.testing.assert_allclose(p, [[x, 0]])
        np.testing.assert_array_equal(m, [2])
        assert not same


@pytest.mark.parametrize("b,expected", [([0, 0, 1], True), ([0, 0, .5], False), ([4, 0, 1], False)])
def test_coincidence_not_same_as_no_intersection(b, expected):
    p, m, same = intersect_circles([0, 0, 1], b)
    assert p.shape == (0, 2) and m.shape == (0,) and same is expected


def test_near_tangency_is_classified_without_epsilon():
    for x, n in [(np.nextafter(2., 0.), 2), (2., 1), (np.nextafter(2., 3.), 0)]:
        p, m, same = intersect_circles([0, 0, 1], [x, 0, 1])
        assert len(p) == n and not same
        np.testing.assert_allclose(m, ([2] if n == 1 else [1]*n))


def test_infinite_line_circle_not_segment():
    p, m = intersect_line_circle([[10, 0], [11, 0]], [0, 0, 1])
    np.testing.assert_allclose(p, [[-1, 0], [1, 0]])
    np.testing.assert_array_equal(m, [1, 1])
    p, m = intersect_line_circle([[10, 1], [11, 1]], [0, 0, 1])
    np.testing.assert_allclose(p, [[0, 1]])
    np.testing.assert_array_equal(m, [2])
    p, m = intersect_line_circle([[10, 2], [11, 2]], [0, 0, 1])
    assert p.shape == (0, 2) and m.shape == (0,)


@pytest.mark.parametrize("reverse", [False, True])
def test_arc_middle_selects_correct_half_and_crossing(reverse):
    a = np.array([[1, 0], [0, 1], [-1, 0]])
    b = np.array([[0, 0], [1, 1], [2, 0]])
    p, m, arcs = intersect_circular_arcs(a[::-1] if reverse else a, b)
    np.testing.assert_allclose(p, [[.5, np.sqrt(.75)]])
    np.testing.assert_array_equal(m, [1])
    assert arcs.shape == (0, 7)


def test_shared_arc_is_separate_from_point_results():
    a = [[5, 0], [0, 5], [-5, 0]]
    b = [[0, 5], [-3, 4], [-5, 0]]
    points, multiplicities, arcs = intersect_circular_arcs(a, b)
    assert points.shape == (0, 2) and multiplicities.shape == (0,)
    np.testing.assert_allclose(arcs, [[0, 0, 5, 0, 5, -5, 0]])


def test_major_arcs_can_overlap_in_two_separate_pieces():
    a = [[5, 0], [0, 5], [0, -5]]
    b = [[-5, 0], [0, -5], [0, 5]]
    p, m, arcs = intersect_circular_arcs(a, b)
    assert p.shape == (0, 2) and m.shape == (0,)
    np.testing.assert_allclose(arcs, [[0, 0, 5, -5, 0, 0, -5], [0, 0, 5, 5, 0, 0, 5]])


def test_semicircles_touch_at_two_isolated_endpoints():
    a = [[5, 0], [0, 5], [-5, 0]]
    b = [[-5, 0], [0, -5], [5, 0]]
    p, m, arcs = intersect_circular_arcs(a, b)
    np.testing.assert_allclose(p, [[-5, 0], [5, 0]])
    assert m.shape == (2,) and np.all(m >= 1)
    assert arcs.shape == (0, 7)


@pytest.mark.parametrize("circle", [[0, 0, 0], [0, 0, -1], [np.inf, 0, 1], [0, np.nan, 1], [0, 1]])
def test_invalid_circle(circle):
    with pytest.raises(ValueError):
        intersect_circles([0, 0, 1], circle)


def test_degenerate_line_and_arcs_are_not_silently_changed():
    with pytest.raises(ValueError):
        intersect_line_circle([[0, 0], [0, 0]], [0, 0, 1])
    arc = [[5, 0], [0, 5], [-5, 0]]
    for malformed in ([[0, 0], [1, 1], [2, 2]], [[5, 0], [5, 0], [0, 5]]):
        with pytest.raises(ValueError):
            intersect_circular_arcs(arc, malformed)


@pytest.mark.parametrize("scale", [1e-200, 1e-100, 1e100, 1e200])
def test_float64_output_when_intermediate_algebraic_terms_are_extreme(scale):
    p, m, same = intersect_circles([0, 0, scale], [scale, 0, scale])
    np.testing.assert_allclose(p/scale, [[.5, -np.sqrt(.75)], [.5, np.sqrt(.75)]], rtol=1e-14)
    np.testing.assert_array_equal(m, [1, 1])
    assert not same
    p, m = intersect_line_circle(np.array([[10, 0], [11, 0]])*scale, [0, 0, scale])
    np.testing.assert_allclose(p/scale, [[-1, 0], [1, 0]], rtol=1e-14)
    np.testing.assert_array_equal(m, [1, 1])
    a = np.array([[5, 0], [0, 5], [-5, 0]])*scale
    _, _, arcs = intersect_circular_arcs(a, a)
    np.testing.assert_allclose(arcs/scale, [[0, 0, 5, 5, 0, -5, 0]], rtol=1e-14)


def test_distinct_outputs_that_round_to_same_point_are_rejected():
    c = float(2**60)
    with pytest.raises(RuntimeError, match="collapse"):
        intersect_line_circle([[c, c], [c + 1024, c]], [c, c, 1])
