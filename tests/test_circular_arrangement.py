import numpy as np
import pytest

from compas_cgal.circular_arrangement import CircularArrangement2


def circle(x=0,y=0,r=1):
    return np.array([[[x-r,y],[x,y+r],[x+r,y]],[[x+r,y],[x,y-r],[x-r,y]]])


def locate(a,q):
    cell,offs,ids=a.locate(q)
    return cell, [ids[s:t].tolist() for s,t in zip(offs[:-1],offs[1:])]


def verify(g,n_components):
    h=g.halfedges
    i=np.arange(len(h))
    np.testing.assert_array_equal(h[h[:,2],2],i)
    np.testing.assert_array_equal(h[h[:,2],:2],h[:,[1,0]])
    np.testing.assert_array_equal(h[h[:,3],4],i)
    np.testing.assert_array_equal(h[h[:,4],3],i)
    np.testing.assert_array_equal(h[h[:,3],0],h[:,1])
    np.testing.assert_array_equal(h[h[:,3],5],h[:,5])
    assert len(g.vertices)-len(h)//2 + g.face_count==1+n_components
    assert len(g.edge_kinds)==len(g.edge_circles)==len(h)//2
    line=g.edge_kinds==0
    assert np.isnan(g.edge_circles[line]).all()
    c=g.edge_circles[~line]
    for end in [0,1]:
        p=g.vertices[h[::2,end][~line]]
        np.testing.assert_allclose(np.linalg.norm(p-c[:,:2],axis=1),c[:,2],rtol=1e-11)
    assert not np.any(h[:,0]==h[:,1])


def test_two_halfcircles_keep_different_edges_with_same_endpoints():
    a=CircularArrangement2(arcs=circle())
    g=a.get_geometry()
    verify(g,1)
    assert g.face_count==2 and len(g.vertices)==2
    np.testing.assert_array_equal(g.halfedges[::2,:2],[[0,1],[0,1]])
    np.testing.assert_array_equal(g.edge_kinds,[-1,1])
    np.testing.assert_array_equal(g.edge_circles,[[0,0,1],[0,0,1]])
    di,src=locate(a, [[0,0],[2,0],[0,1],[0,-1],[1,0]])
    np.testing.assert_array_equal(di[:,0],[2,2,1,1,0])
    assert di[0,1]!=0 and di[1,1]==0
    assert src==[[],[],[0],[1],[0,1]]


def test_line_crosses_arcs_and_divides_face():
    a=CircularArrangement2(segments=[[[0,-2],[0,2]]],arcs=circle())
    g=a.get_geometry()
    verify(g,1)
    assert len(g.vertices)==6 and len(g.edge_kinds)==7 and g.face_count==3
    loc,sources=locate(a,[[0,1],[0,-1],[0,0],[.5,0],[-.5,0],[2,0]])
    np.testing.assert_array_equal(loc[:,0],[0,0,1,2,2,2])
    assert len(set(loc[3:,1]))==3
    assert sources==[[0,1],[0,2],[0],[],[],[]]
    assert np.count_nonzero(g.edge_kinds==0)==3


def test_exact_tangency_does_not_make_spurious_face():
    a=CircularArrangement2(segments=[[[-2,1],[2,1]]],arcs=circle())
    g=a.get_geometry()
    verify(g,1)
    assert len(g.vertices)==5 and len(g.edge_kinds)==5 and g.face_count==2
    di,src=locate(a,[[0,1],[0,.5],[0,1.5],[-1.5,1]])
    np.testing.assert_array_equal(di[:,0],[0,2,2,1])
    assert src==[[0,1],[],[],[0]]


def test_arc_overlap_reverse_and_partial_sources():
    a=CircularArrangement2(arcs=[[[-5,0],[0,5],[5,0]],
                                  [[0,5],[-3,4],[-5,0]],
                                  [[5,0],[0,5],[-5,0]]])
    g=a.get_geometry()
    verify(g,1)
    assert len(g.vertices)==3 and g.face_count==1 and len(g.edge_kinds)==2
    di,src=locate(a,[[-3,4],[3,4],[0,5],[0,0]])
    np.testing.assert_array_equal(di[:,0],[1,1,0,2])
    assert src==[[0,1,2],[0,2],[0,1,2],[]]


def test_major_arc_is_selected_by_interior_witness():
    a=CircularArrangement2(arcs=[[[5,0],[0,5],[0,-5]]])
    g=a.get_geometry()
    verify(g,1)
    assert len(g.edge_kinds)==2 and g.face_count==1
    di,src=locate(a,[[3,4],[-3,-4],[3,-4],[-5,0]])
    np.testing.assert_array_equal(di[:,0],[1,1,2,0])
    assert src==[[0],[0],[],[0]]


def test_two_circles_touch_at_exact_vertex_with_two_faces():
    a=CircularArrangement2(arcs=np.concatenate([circle(),circle(x=2)]))
    g=a.get_geometry()
    verify(g,1)
    assert len(g.vertices)==3 and len(g.edge_kinds)==4 and g.face_count==3
    di,src=locate(a,[[1,0],[0,0],[2,0],[1,.5]])
    assert src[0]==[0,1,2,3] and len(set(di[1:,1]))==3


@pytest.mark.parametrize("scale",[2.**-400,2.**400])
def test_homogeneous_scales_preserve_radius_and_algebraic_intersections(scale):
    a=CircularArrangement2(segments=np.array([[[-2,.5],[2,.5]]])*scale,arcs=circle()*scale)
    g=a.get_geometry()
    assert g.face_count==3 and len(g.vertices)==6
    h=g.vertices[np.isclose(g.vertices[:,1]/scale,.5)]/scale
    np.testing.assert_allclose(h[:,0],[-2,-np.sqrt(.75),np.sqrt(.75),2],atol=1e-12)
    np.testing.assert_allclose(g.edge_circles[g.edge_kinds!=0,2]/scale,1.,rtol=1e-12)


def test_empty_and_invalid_curves_and_query_formats():
    a=CircularArrangement2()
    verify(a.get_geometry(),0)
    assert a.locate([[1,2]])[0].tolist()==[[2,0]]
    for arcs in [[[[0,0],[1,1],[2,2]]], [[[0,0],[1,1],[0,0]]], [[[np.nan,0],[0,1],[1,0]]]]:
        with pytest.raises(ValueError):
            CircularArrangement2(arcs=arcs)
    with pytest.raises(ValueError):
        CircularArrangement2(segments=[[[0,0],[0,0]]])
    with pytest.raises(ValueError):
        a.locate([[np.inf,0]])
