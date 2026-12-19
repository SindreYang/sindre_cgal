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


def test_select_constraint_protects_shared_and_unselected_vertices():
    overlap = [[0, 0], [1, 0], [2, 0], [3, 0], [4, 0]]
    other = [[0, 0], [1, 0], [2, 0]]
    a, b = simplify_planar_polylines([overlap, other], 0, constraint=0)
    np.testing.assert_array_equal(a, [[0, 0], [1, 0], [2, 0], [4, 0]])
    np.testing.assert_array_equal(b, other)
    with pytest.raises(ValueError, match="constraint"):
        simplify_planar_polylines([overlap, other], 0, constraint=2)


def test_explicit_protection_and_native_ratio_keep_caller_vertices():
    line = [[i, 0] for i in range(6)]
    [simple] = simplify_planar_polylines([line], 0, protected_vertices=[[1]])
    np.testing.assert_array_equal(simple, [[0, 0], [1, 0], [5, 0]])
    [simple] = simplify_planar_polylines([line], 0, target_vertex_ratio=0.5)
    assert len(simple) == 3  # 不计 CGAL 的共线支撑点。
    with pytest.raises(ValueError, match="protected"):
        simplify_planar_polylines([line], 0, protected_vertices=[[-1]])


@pytest.mark.parametrize("cost", ["scaled", "hybrid"])
def test_native_relative_cost_routes(cost):
    line = [[0, 0], [1, 0.25], [2, 0]]
    background = [[0, 2], [1, 2], [2, 2]]
    a, _ = simplify_planar_polylines([line, background], 1, cost=cost)
    np.testing.assert_array_equal(a, [line[0], line[-1]])
    with pytest.raises(ValueError, match="non-collinear"):
        simplify_planar_polylines([[[0, 0], [1, 0], [2, 0]]], 1, cost=cost)
    if cost == "hybrid":
        with pytest.raises(ValueError, match="hybrid_scale"):
            simplify_planar_polylines([line], 1, cost=cost, hybrid_scale=0)


def test_holes_are_simplified_as_a_region():
    from sindre_cgal.polylines import simplify_planar_polygon_with_holes

    outer = [[0, 0], [2, 0], [4, 0], [4, 4], [0, 4], [0, 0]]
    hole = [[1, 1], [1, 3], [2, 3], [3, 3], [3, 1]]
    a, b = simplify_planar_polygon_with_holes([outer, hole], 0)
    assert len(a) == len(b) == 4
    assert tuple(np.min(b, axis=0)) == (1, 1)
    assert np.all(np.max(b, axis=0) < np.max(a, axis=0))
    with pytest.raises(ValueError):
        simplify_planar_polygon_with_holes([outer, np.asarray(hole)+10], 0)


def test_persistent_native_history_changes_later_cost():
    from sindre_cgal.polylines import PlanarPolylineSimplifier

    original = [[0, 0], [1, 0.8], [2, 1], [3, 0.8], [4, 0]]
    state = PlanarPolylineSimplifier([original])
    [first] = state.simplify(.21)
    assert len(first) == 4
    np.testing.assert_array_equal(state.get_constraint_history()[0], original)
    assert len(state.simplify(.85)[0]) >= 3
    assert len(simplify_planar_polylines([first], .85)[0]) == 2
