"""精确原生可见域会话、针状边及扇区。"""

import numpy as np
import pytest

from sindre_cgal.planar_polygons import get_visibility_polygon
from sindre_cgal.planar_visibility import PlanarVisibilitySession


def edges(points):
    values = np.asarray(points, dtype=float)
    return np.c_[values, np.roll(values, -1, axis=0)]


def area(points):
    p, q = points.T
    return 0.5 * (p @ np.roll(q, -1) - q @ np.roll(p, -1))


def test_upstream_simple_visibility_returns_real_needles():
    # CGAL 6.2.1 examples/Visibility_2/simple_polygon_visibility_2.cpp
    polygon = [[0, 4], [0, 0], [3, 2], [4, 0], [4, 4], [1, 2]]
    q = [0.5, 2.0]
    raw = PlanarVisibilitySession([polygon], method="simple_polygon", regularized=False)
    regular = PlanarVisibilitySession([polygon], method="simple_polygon")
    ring, needles = raw.query(q)
    ordinary, empty = regular.query(q)
    assert len(needles) > 0 and empty.shape == (0, 2, 2)
    assert area(ring) == pytest.approx(area(ordinary))
    assert any(np.all(n[:, 1] == 2) and np.max(n[:, 0]) == 4 for n in needles)


def test_ambiguous_pinch_selects_left_and_right_bounded_sectors():
    left = edges([[0, 0], [2, 0], [2, 2], [0, 2]])
    right = edges([[2, 2], [4, 2], [4, 4], [2, 4]])
    state = PlanarVisibilitySession.from_segments(np.r_[left, right], method="rotational_sweep")
    with pytest.raises(ValueError, match="Ambiguous visibility sector"):
        state.query([2, 2])
    ring_left, _ = state.query([2, 2], incoming=[2, 0])
    ring_right, _ = state.query([2, 2], incoming=[2, 4])
    assert area(ring_left) == pytest.approx(4)
    assert area(ring_right) == pytest.approx(4)
    assert ring_left.max(axis=0).tolist() == [2, 2]
    assert ring_right.min(axis=0).tolist() == [2, 2]


@pytest.mark.parametrize("method", ["triangular_expansion", "rotational_sweep"])
def test_visibility_reuses_native_solver_without_overwriting_previous_output(method):
    outer = [[0, 0], [6, 0], [6, 6], [0, 6]]
    hole = [[2, 2], [2, 4], [4, 4], [4, 2]]
    state = PlanarVisibilitySession([outer, hole], method=method)
    a, _ = state.query([1, 3])
    before = a.copy()
    b, _ = state.query([5, 3])
    later, _ = state.query([1, 3])
    np.testing.assert_array_equal(a, before)
    assert area(later) == pytest.approx(area(a))
    assert area(b) == pytest.approx(area(get_visibility_polygon([outer, hole], [5, 3], method=method)))
    with pytest.raises(ValueError, match="bounded face"):
        state.query([3, 3])


def test_simple_polygon_visibility_accepts_pinched_face_without_inner_ccb():
    outer = edges([[0, 0], [6, 0], [6, 6], [0, 6], [0, 3]])
    pocket = edges([[0, 3], [3, 2], [3, 4]])
    both = np.r_[outer, pocket]
    q = [5, 3]
    simple = PlanarVisibilitySession.from_segments(both, method="simple_polygon")
    rotational = PlanarVisibilitySession.from_segments(both, method="rotational_sweep")
    raw, _ = simple.query(q)
    expected, _ = rotational.query(q)
    assert 0 < area(raw) < 36
    assert area(raw) == pytest.approx(area(expected))
