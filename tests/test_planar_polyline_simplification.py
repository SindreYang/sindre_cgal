import numpy as np
import pytest

from sindre_cgal.polylines import simplify_planar_polylines


def test_existing_crossing_is_a_shared_junction_after_simplification():
    a = [[-1., 0.], [-.5, 0.], [.5, 0.], [1., 0.]]
    b = [[0., -1.], [0., -.5], [0., .5], [0., 1.]]
    x, y = simplify_planar_polylines([a, b], .01)
    np.testing.assert_array_equal(x, [[-1, 0], [0, 0], [1, 0]])
    np.testing.assert_array_equal(y, [[0, -1], [0, 0], [0, 1]])


def test_shortcut_cannot_create_a_new_crossing():
    a = [[-1., 0.], [0., 1.], [1., 0.]]
    b = [[0., -.25], [0., .25]]
    x, y = simplify_planar_polylines([a, b], 100)
    np.testing.assert_array_equal(x, a)
    np.testing.assert_array_equal(y, b)


def test_exact_intersection_reused_when_converted_to_float():
    a = [[0., 0.], [1., 0.]]
    b = [[0., -1.], [1., 2.]]
    x, y = simplify_planar_polylines([a, b], .01)
    assert x.shape == y.shape == (3, 2)
    np.testing.assert_allclose(x[1], [1. / 3., 0.])
    np.testing.assert_array_equal(x[1], y[1])


def test_mixed_closed_and_open_constraints():
    ring = [[0., 0.], [1., 0.], [2., 0.], [2., 2.], [0., 2.], [0., 0.]]
    line = [[-2., 0.], [-1.5, .02], [-1., 0.]]
    closed, open_ = simplify_planar_polylines([ring, line], .1, closed=[True, False])
    assert {tuple(p) for p in closed} == {(0., 0.), (2., 0.), (2., 2.), (0., 2.)}
    assert len(closed) == 4
    np.testing.assert_array_equal(open_, [line[0], line[-1]])


def test_threshold_is_in_original_length_units():
    line = [[0, 0], [1, .25], [2, 0]]
    anchor = [[0, 2], [2, 2]]
    assert len(simplify_planar_polylines([line, anchor], .24)[0]) == 3
    assert len(simplify_planar_polylines([line, anchor], .25)[0]) == 2
    assert simplify_planar_polylines([], 0) == []


@pytest.mark.parametrize("lines,kwargs,message", [
    ([[[0, 0], [1, 1]]], {"closed": [True, False]}, "boolean"),
    ([[[0, 0], [1, 1]]], {"closed": True}, "three"),
    ([[[0, 0], [0, 0], [1, 1]]], {}, "distinct"),
    ([[[0, 0], [1, 1], [2, 2]]], {"closed": True}, "collinear"),
    ([[[0, 0, 0], [1, 1, 1]]], {}, "Nx2"),
])
def test_invalid_input(lines, kwargs, message):
    with pytest.raises(ValueError, match=message):
        simplify_planar_polylines(lines, .1, **kwargs)


def test_straight_collinear_line_simplifies_at_zero_tolerance():
    result = simplify_planar_polylines([[[0, 0], [1, 0], [2, 0]]], 0)
    np.testing.assert_array_equal(result[0], [[0, 0], [2, 0]])


def test_planar_target_count_excludes_collinear_auxiliary_vertex():
    line = [[x, 0] for x in range(6)]
    [result] = simplify_planar_polylines([line], 0, target_vertex_count=4)
    assert len(result) == 4
    np.testing.assert_array_equal(result[[0, -1]], [line[0], line[-1]])


def test_planar_target_count_shared_junction_and_topology_limit():
    horizontal = [[-2, 0], [-1, 0], [1, 0], [2, 0]]
    vertical = [[0, -2], [0, -1], [0, 1], [0, 2]]
    lines = simplify_planar_polylines([horizontal, vertical], 0, target_vertex_count=6)
    assert len(np.unique(np.concatenate(lines), axis=0)) == 6
    assert sum(map(len, lines)) == 7
    blocked = simplify_planar_polylines([horizontal, vertical], 0, target_vertex_count=1)
    assert len(np.unique(np.concatenate(blocked), axis=0)) == 5


def test_planar_target_count_respects_distance_limit():
    line = [[0, 0], [1, 1], [2, 0]]
    [result] = simplify_planar_polylines([line], 0, target_vertex_count=2)
    np.testing.assert_array_equal(result, line)


@pytest.mark.parametrize("target", [0, -1, 1.0, True, 2**31])
def test_invalid_planar_target_count(target):
    with pytest.raises(ValueError, match="target_vertex_count"):
        simplify_planar_polylines([], 0, target_vertex_count=target)
