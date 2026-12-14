"""验证带孔区域遮挡、边界视点和精确轮廓合同。"""
import numpy as np
import pytest

from sindre_cgal.planar_polygons import get_visibility_polygon, polygon_boolean

OUTER = [[0,0],[10,0],[10,10],[0,10]]
HOLE = [[4,4],[6,4],[6,6],[4,6]]


def area(ring):
    x,y = np.asarray(ring).T
    return (x @ np.roll(y,-1) - y @ np.roll(x,-1))/2


@pytest.mark.parametrize("query", [[1,1],[0,1],[0,0]])
def test_convex_region_interior_edge_vertex(query):
    ring = get_visibility_polygon([OUTER[::-1]],query)
    assert area(ring) == 100
    assert set(map(tuple,ring)) == set(map(tuple,OUTER))


def test_hole_blocks_view_and_input_winding_is_normalized():
    ring = get_visibility_polygon([OUTER, HOLE], [2,5])
    assert 0 < area(ring) < 96
    blind_patch = [[8,4.5],[9,4.5],[9,5.5],[8,5.5]]
    visible_patch = [[1,4.5],[1.5,4.5],[1.5,5.5],[1,5.5]]
    assert polygon_boolean([[ring]],[[blind_patch]],operation="intersection") == []
    [[patch]] = polygon_boolean([[ring]],[[visible_patch]],operation="intersection")
    assert area(patch) == pytest.approx(0.5)
    assert polygon_boolean([[ring]],[[HOLE]],operation="intersection") == []


@pytest.mark.parametrize("query", [[4,5],[4,4]])
def test_hole_boundary_view_is_facing_region(query):
    ring = get_visibility_polygon([OUTER,HOLE],query)
    assert 0 < area(ring) <= 96
    assert polygon_boolean([[ring]],[[HOLE]],operation="intersection") == []


@pytest.mark.parametrize("polygon,query", [
    ([OUTER,HOLE],[5,5]), ([OUTER],[-1,5]), ([OUTER],[np.inf,1]),
    ([OUTER,[[12,12],[13,12],[13,13],[12,13]]],[1,1]),
])
def test_rejects_invalid_queries_or_region(polygon,query):
    with pytest.raises(ValueError):
        get_visibility_polygon(polygon,query)


# 凹边遮挡和边界视点不能仅由凸环验收。
CONCAVE = [[0,0],[8,0],[8,2],[2,2],[2,8],[0,8]]


@pytest.mark.parametrize("method", ["rotational_sweep", "simple_polygon"])
@pytest.mark.parametrize("query", [[1,4],[0,4],[2,2]])
def test_native_strategy_matches_default_on_concave_region(method, query):
    expected = get_visibility_polygon([CONCAVE],query)
    actual = get_visibility_polygon([CONCAVE],query,method=method)
    assert area(actual) > 0
    assert polygon_boolean([[actual]],[[expected]],operation="xor") == []


@pytest.mark.parametrize("query", [[2,5],[4,5],[4,4],[0,5],[0,2]])
def test_rotational_sweep_matches_default_on_holed_region(query):
    expected = get_visibility_polygon([OUTER,HOLE],query)
    actual = get_visibility_polygon([OUTER,HOLE],query,method="rotational_sweep")
    assert area(actual) > 0
    assert polygon_boolean([[actual]],[[expected]],operation="xor") == []


def test_visibility_strategy_rejects_holes_for_simple_and_unknown():
    with pytest.raises(ValueError, match="without holes"):
        get_visibility_polygon([OUTER,HOLE],[2,5],method="simple_polygon")
    with pytest.raises(ValueError, match="Unknown visibility method"):
        get_visibility_polygon([OUTER],[2,5],method="unknown")


@pytest.mark.parametrize("method", ["rotational_sweep", "simple_polygon"])
def test_visibility_strategy_convex_boundary_vertex(method):
    actual = get_visibility_polygon([OUTER],[0,0],method=method)
    assert set(map(tuple,actual)) == set(map(tuple,OUTER))
    assert area(actual) == 100
