"""范围拓扑、无界集合及解析圆边结果。"""

import numpy as np
import pytest

from sindre_cgal.planar_sets import PlanarPolygonSet, circular_polygon_boolean, connect_polygon_holes


def square(x, y, size):
    return np.asarray([[x, y], [x + size, y], [x + size, y + size], [x, y + size]], dtype=float)


def area(ring):
    a, b = ring.T
    return 0.5 * np.sum(a * np.roll(b, -1) - b * np.roll(a, -1))


def test_planar_range_union_intersection_and_xor():
    batch = [[square(0, 0, 2)], [square(1, 0, 2)], [square(1, 1, 2)]]
    for method, witness in (("union", 8), ("intersection", 1), ("xor", 6)):
        result = PlanarPolygonSet(batch, aggregate=method).get_components()
        assert sum(area(r) for p in result for r in p) == pytest.approx(witness)
    assert PlanarPolygonSet([], aggregate="intersection").get_components() == [[None]]


def test_persistent_linear_relations_complement_and_component_locations():
    outer, hole = square(0, 0, 6), square(2, 2, 2)
    state = PlanarPolygonSet([[outer, hole]])
    peer = PlanarPolygonSet([[square(6, 0, 2)]])
    assert state.get_relation(peer) == 0
    assert state.get_relation(PlanarPolygonSet([[square(1, 0, 2)]])) == 1
    assert state.get_relation(PlanarPolygonSet([[square(10, 0, 1)]])) == -1
    assert len(state.locate([0, 1])) == 2
    assert state.locate([3, 3]) is None
    np.testing.assert_array_equal(state.get_point_relations([[1, 1], [2, 2], [3, 3]]), [1, 0, -1])
    state.complement()
    assert state.locate([20, 20])[0] is None
    assert len(state.get_components()) == 2
    state.complement()
    state.apply(peer, operation="union")
    assert state.get_relation(peer) == 1
    assert len(peer.get_components()) == 1
    state.apply(state, operation="xor")
    assert state.get_components() == []


def test_native_disjoint_insertion_keeps_previous_on_rejection():
    state = PlanarPolygonSet([[square(0, 0, 1)]])
    state.insert_disjoint([square(2, 0, 1)])
    with pytest.raises(ValueError, match="forbids contacts"):
        state.insert_disjoint([square(1, 0, 1)])
    assert len(state.get_components()) == 2


def test_connect_holes_is_a_single_zero_width_walk():
    walk = connect_polygon_holes([square(0, 0, 6), square(2, 2, 2)])
    assert walk.shape[1] == 2 and len(np.unique(walk, axis=0)) < len(walk)
    assert abs(area(walk)) == pytest.approx(32)


def test_exact_circular_boolean_retains_circles_and_line_segments():
    disk = [[-2, 0, 0, -2, 2, 0], [2, 0, 0, 2, -2, 0]]
    half = [[0, -3, np.nan, np.nan, 3, -3], [3, -3, np.nan, np.nan, 3, 3],
            [3, 3, np.nan, np.nan, 0, 3], [0, 3, np.nan, np.nan, 0, -3]]
    result = circular_polygon_boolean([[disk]], [[half]], operation="intersection")
    assert len(result) == 1 and len(result[0]) == 1
    loop = result[0][0]
    assert set(loop.kinds) == {0, 1}
    circle = loop.curves[loop.kinds != 0, 4:]
    np.testing.assert_allclose(circle, np.tile([0, 0, 2], (len(circle), 1)))
    with pytest.raises(ValueError, match="closed"):
        circular_polygon_boolean([[disk + [[-2, 0, np.nan, np.nan, -3, 1]]]], [], operation="union")
