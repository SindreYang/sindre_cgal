from fractions import Fraction

import numpy as np
import pytest

from sindre_cgal.spherical_nef import SphericalNefSet


X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
NX, NY, NZ = (-1, 0, 0), (0, -1, 0), (0, 0, -1)


def test_hemisphere_halfloop_and_both_extreme_sets():
    closed = SphericalNefSet.from_hemisphere(Z)
    opened = SphericalNefSet.from_hemisphere(Z, closed=False)
    empty, sphere = SphericalNefSet.empty(), SphericalNefSet.sphere()
    assert empty.is_empty() and not empty.is_sphere()
    assert sphere.is_sphere() and not sphere.is_empty()
    assert empty < opened < closed < sphere
    assert sphere > closed >= opened
    assert closed == SphericalNefSet.from_hemisphere((0, 0, Fraction(1, 3)))
    np.testing.assert_array_equal(closed.contains([X, Z, NZ]), [True, True, False])
    np.testing.assert_array_equal(opened.contains([X, Z, NZ]), [False, True, False])
    kind, index, mark = opened.get_location(X)
    assert (kind, mark) == ("halfloop", False)
    graph = opened.get_sphere_map()
    loop = graph["halfloops"][index]
    assert graph["halfloops"][loop["twin"]]["twin"] == index
    assert {f["selected"] for f in graph["faces"]} == {False, True}
    assert opened.get_location(Z)[0] == "face"


def test_boolean_topology_and_isolated_members_are_exact():
    a = SphericalNefSet.from_hemisphere(Z)
    b = SphericalNefSet.from_hemisphere(NZ)
    line = a & b
    assert not line.is_empty()
    assert line.interior().is_empty()
    assert line == a.boundary() == b.boundary()
    assert (a | b).is_sphere()
    assert a.interior() == a - b
    assert ~line == a ^ b
    assert (~a).closure() == b
    assert (~a).regularization() == b
    p = SphericalNefSet.from_point((Fraction(1, 17), 0, 0))
    assert not p.is_empty()
    assert p < line
    assert p == p.boundary() == p.closure()
    assert p.regularization().is_empty()
    assert not (~p).is_sphere()
    assert (p | ~p).is_sphere()
    assert p.get_location((101, 0, 0)) == ("vertex", 0, True)
    assert p.get_sphere_map()["vertices"][0]["direction"] == X


def test_general_oriented_polygon_and_topology():
    # 旧的凸半球求交接口不接受赤道端点。
    ring = [X, Y, Z]
    p = SphericalNefSet.from_polygon(ring)
    q = SphericalNefSet.from_polygon(ring[::-1], closed=False)
    expect = SphericalNefSet.from_hemisphere(X) & SphericalNefSet.from_hemisphere(Y) & SphericalNefSet.from_hemisphere(Z)
    assert p == expect and q == ~expect
    assert q.closure() == (~p) | p.boundary()
    np.testing.assert_array_equal(p.contains([(1, 1, 1), (1, 1, -1), X, NZ]), [True, False, True, False])
    graph = p.get_sphere_map()
    assert len(graph["vertices"]) == 3
    for i, e in enumerate(graph["halfedges"]):
        assert graph["halfedges"][e["twin"]]["twin"] == i
        assert graph["halfedges"][e["next"]]["source"] == e["target"]

    concave = SphericalNefSet.from_polygon([(1, 0, 1), (5, 0, 1), (5, 5, 1), (3, 2, 1), (1, 5, 1)])
    np.testing.assert_array_equal(concave.contains([(2, 1, 1), (4, 1, 1), (3, 4, 1), (0, 0, -1)]),
                                  [True, True, False, False])


def test_explicit_great_circles_long_half_and_open_arcs():
    long_arc = SphericalNefSet.from_arcs([(X, Y)], normals=[NZ])
    half = SphericalNefSet.from_arcs([(X, NX)], normals=[Z])
    np.testing.assert_array_equal(long_arc.contains([NX, NY, (1, 1, 0), X]), [True, True, False, True])
    np.testing.assert_array_equal(half.contains([X, Y, NX, NY]), [True, True, True, False])
    opened = SphericalNefSet.from_arcs([(X, NX), (Y, Z)], normals=[Z, X], closed=False)
    np.testing.assert_array_equal(opened.contains([X, Y, Z, (0, 1, 1)]), [False, True, False, True])
    assert opened.interior().is_empty()
    assert SphericalNefSet.from_arcs([]).is_empty()


def test_reject_invalid_coordinates_arcs_and_self_crossing():
    for q in [(0, 0, 0), (float("inf"), 0, 0), (1, 2)]:
        with pytest.raises(ValueError):
            SphericalNefSet.from_point(q)
    with pytest.raises(ValueError):
        SphericalNefSet.from_arcs([(X, NX)])
    with pytest.raises(ValueError):
        SphericalNefSet.from_arcs([(X, Y)], normals=[X])
    with pytest.raises(ValueError):
        SphericalNefSet.from_polygon([(1, 1, 1), (-1, -1, 1), (1, -1, 1), (-1, 1, 1)])
    with pytest.raises(TypeError):
        SphericalNefSet.from_hemisphere(Z, closed=1)


def test_isolated_point_booleans_preserve_membership_in_both_hemispheres():
    cap = SphericalNefSet.from_hemisphere(Z, closed=False)
    inside, outside = SphericalNefSet.from_point((2, 1, 3)), SphericalNefSet.from_point((2, 1, -3))
    assert (inside & cap) == (cap & inside) == inside
    assert not (outside <= cap)
    assert (outside & cap).is_empty()
    np.testing.assert_array_equal((cap - inside).contains([(2, 1, 3), Z, NZ]), [False, True, False])
