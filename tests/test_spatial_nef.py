"""三维 Nef 集合：开闭边界、低维集合、无界区域及精确查询。"""
from fractions import Fraction

import numpy as np
import pytest

from compas_cgal.spatial_nef import SpatialNefSet


def hs(a,b,c,d=0,closed=True):
    return SpatialNefSet.from_halfspace([a,b,c,d],closed=closed)


def cube(closed=True):
    answer=SpatialNefSet.complete()
    for a,b,c in ([1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]):
        answer=answer & hs(a,b,c,1,closed=closed)
    return answer


def test_axis_aligned_halfspace_open_and_closed_exact_binary_threshold():
    xx=np.array([np.nextafter(.1,-np.inf),.1,np.nextafter(.1,np.inf),-3e20,3e20])
    pts=np.column_stack([xx,np.ones(5),np.zeros(5)])
    closed,dimensions=hs(1,0,0,-.1).locate(pts)
    opened,other_dim=hs(1,0,0,-.1,closed=False).locate(pts)
    np.testing.assert_array_equal(closed,[False,True,True,False,True])
    np.testing.assert_array_equal(opened,[False,False,True,False,True])
    np.testing.assert_array_equal(dimensions,[3,2,3,3,3])
    np.testing.assert_array_equal(other_dim,dimensions)


def test_oblique_homogeneous_and_exact_rational_coefficients():
    coeff=np.array([.3,-.625,7.125,-.1])
    points=np.random.default_rng(11).uniform(-3,3,(50,3))
    expected=[sum(Fraction(a)*Fraction(b) for a,b in zip(coeff,[*p,1]))>0 for p in points]
    out=SpatialNefSet.from_halfspace(coeff,closed=False).contains(points)
    np.testing.assert_array_equal(out,expected)


def test_cube_exterior_volume_face_edge_vertex_dimensions():
    pts=[[0.,0.,0.],[1.,0.,0.],[1.,1.,0.],[1.,1.,1.],[2.,1.,1.]]
    a,d=cube().locate(pts)
    np.testing.assert_array_equal(a,[True,True,True,True,False])
    np.testing.assert_array_equal(d,[3,2,1,0,3])
    np.testing.assert_array_equal(cube(False).contains(pts),[True,False,False,False,False])


def test_defining_pure_faces_edges_and_points():
    xy=hs(0,0,1)&hs(0,0,-1)
    x=xy&hs(0,1,0)&hs(0,-1,0)
    origin=x&hs(1,0,0)&hs(-1,0,0)
    query=[[0,0,0],[2,0,0],[0,2,0],[0,0,2]]
    np.testing.assert_array_equal(xy.contains(query),[True,True,True,False])
    np.testing.assert_array_equal(x.contains(query),[True,True,False,False])
    np.testing.assert_array_equal(origin.contains(query),[True,False,False,False])
    np.testing.assert_array_equal(origin.locate(query)[1],[0,3,3,3])
    np.testing.assert_array_equal(x.regularization().contains(query),[False]*4)
    np.testing.assert_array_equal(x.boundary().contains(query),x.contains(query))


def test_boolean_set_difference_neither_regularizes_nor_mutates():
    a=hs(1,0,0)
    b=hs(0,1,0,closed=False)
    pts=[[0,0,4],[1,-1,0],[1,1,0],[-1,-1,-1],[-1,1,0]]
    av=np.array([True,True,True,False,False])
    bv=np.array([False,False,True,False,True])
    for op,expected in [(a&b,av&bv),(a|b,av|bv),(a-b,av&~bv),(a^b,av^bv),(~a,~av)]:
        np.testing.assert_array_equal(op.contains(pts),expected)
    np.testing.assert_array_equal(a.contains(pts),av)
    np.testing.assert_array_equal(b.contains(pts),bv)


def test_open_boundary_closure_and_interior():
    n=hs(1,0,0,closed=False)
    query=[[0,0,0],[1,0,0],[-1,0,0]]
    np.testing.assert_array_equal(n.boundary().contains(query),[True,False,False])
    np.testing.assert_array_equal(n.closure().contains(query),[True,True,False])
    np.testing.assert_array_equal(n.closure().interior().contains(query),[False,True,False])
    np.testing.assert_array_equal(n.regularization().contains(query),[True,True,False])


def test_empty_complete_and_zero_query_rows():
    points=[[0,0,0],[-2,3,4]]
    np.testing.assert_array_equal(SpatialNefSet.complete().contains(points),[True,True])
    np.testing.assert_array_equal(SpatialNefSet.empty().contains(points),[False,False])
    m,d=SpatialNefSet.empty().locate(np.empty((0,3)))
    assert m.dtype==bool and d.dtype==np.int32 and m.shape==d.shape==(0,)


@pytest.mark.parametrize("coeff,msg", [
    ([0,0,0,5],"nonzero"),
    ([1,np.inf,0,1],"finite"),
    ([1,0,0,np.nan],"finite"),
    ([1,0,0],"coefficients"),
])
def test_invalid_halfspace(coeff,msg):
    with pytest.raises(ValueError,match=msg):
        SpatialNefSet.from_halfspace(coeff)


@pytest.mark.parametrize("points,msg", [
    ([[1,2]],"query points"), ([[1,2,np.nan]],"finite"),
    ([[1,2,np.inf]],"finite"),
])
def test_invalid_query(points,msg):
    with pytest.raises(ValueError,match=msg):
        hs(1,0,0).contains(points)
