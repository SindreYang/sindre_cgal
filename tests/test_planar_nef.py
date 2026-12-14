import numpy as np
import pytest

from sindre_cgal.planar_nef import PlanarNefSet


def rect(x0,x1,y0,y1,**kw):
    return PlanarNefSet.from_polygon([[x0,y0],[x1,y0],[x1,y1],[x0,y1]],**kw)


def test_closed_touching_edge_and_corner_are_kept():
    a=rect(0,1,0,1)
    edge=a&rect(1,2,0,1)
    corner=a&rect(1,2,1,2)
    p=[[1,.5],[1,1],[.9,.9],[2,2]]
    np.testing.assert_array_equal(edge.contains(p),[True,True,False,False])
    np.testing.assert_array_equal(corner.contains(p),[False,True,False,False])
    assert not np.any(edge.interior().contains(p))
    assert not np.any((a&rect(1,2,0,1,closed=False)).contains(p))


def test_open_interior_closure_boundary_nested():
    outer=rect(0,3,0,3,closed=False)
    hole=rect(1,2,1,2)
    shape=outer-hole
    p=np.array([[0,1],[1,1],[1.5,1.5],[.5,.5],[0,0],[3,3]])
    np.testing.assert_array_equal(shape.contains(p),[False,False,False,True,False,False])
    np.testing.assert_array_equal(shape.closure().contains(p),[True,True,False,True,True,True])
    np.testing.assert_array_equal(shape.boundary().contains(p),[True,True,False,False,True,True])
    np.testing.assert_array_equal(shape.interior().contains(p),shape.contains(p))


def test_halfplanes_and_complement_including_line_only():
    a=PlanarNefSet.from_halfplane([1,0,0])
    b=PlanarNefSet.from_halfplane([-1,0,0])
    c=PlanarNefSet.from_halfplane([0,1,-2],closed=False)
    p=[[-1,5],[0,5],[0,2],[0,1],[1,5]]
    np.testing.assert_array_equal(a.contains(p),[False,True,True,True,True])
    np.testing.assert_array_equal((a&b&c).contains(p),[False,True,False,False,False])
    np.testing.assert_array_equal((~a).contains(p),[True,False,False,False,False])
    assert (a|b).contains(p).all()
    np.testing.assert_array_equal((a^b).contains(p),[True,False,False,False,True])


def test_ring_winding_and_repeated_endpoint():
    p=[[0,0],[1,0],[1,1],[0,1],[0,0]]
    left=PlanarNefSet.from_polygon(p)
    right=PlanarNefSet.from_polygon(p[::-1])
    q=[[.5,.5],[.5,1],[1.5,1.5]]
    np.testing.assert_array_equal(left.contains(q),right.contains(q))
    assert left.contains(np.empty((0,2))).shape==(0,)


@pytest.mark.parametrize("points", [[[0,0],[1,0],[2,0]],[[0,0],[2,2],[0,2],[2,0]],[[2,1],[3,1]],
                                    [[0,0],[np.inf,1],[1,1]],[[0,0],[1,0],[1,0],[0,1]]])
def test_invalid_polygon(points):
    with pytest.raises(ValueError):
        PlanarNefSet.from_polygon(points)


def test_invalid_halfplanes_and_queries():
    for ab in [[0,0,1],[np.nan,1,2],[1],[1,2,np.inf]]:
        with pytest.raises(ValueError):
            PlanarNefSet.from_halfplane(ab)
    x=rect(0,1,0,1)
    with pytest.raises(ValueError):
        x.contains([[np.nan,0]])
    with pytest.raises(TypeError):
        x&1


def test_extreme_set_predicates_on_polygon_and_boolean_results():
    region = rect(0, 1, 0, 1)
    empty = region - region
    plane = ~empty
    assert empty.is_empty() is True
    assert empty.is_plane() is False
    assert plane.is_plane() is True
    assert plane.is_empty() is False
    assert region.is_empty() is False
    assert region.is_plane() is False


@pytest.mark.parametrize("other", [(1, 2, 0, 1), (1, 2, 1, 2)])
def test_extreme_set_predicates_keep_low_dimensional_parts(other):
    feature = rect(0, 1, 0, 1) & rect(*other)
    assert feature.is_empty() is False
    assert feature.is_plane() is False
    assert (~feature).is_plane() is False
    assert feature.interior().is_empty() is True


def test_extreme_set_predicates_respect_unbounded_open_boundaries():
    right = PlanarNefSet.from_halfplane([1, 0, 0], closed=False)
    left = PlanarNefSet.from_halfplane([-1, 0, 0])
    assert (right & left).is_empty() is True
    assert (right | left).is_plane() is True
    assert (right | left.interior()).is_plane() is False
