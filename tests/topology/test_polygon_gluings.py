import numpy as np
import pytest

from sindre_cgal.polygon_gluings import analyze_polygon_edge_gluings


def boundary_lists(result):
    return [result.boundary_halfedges[a:b].tolist() for a,b in zip(result.boundary_offsets[:-1],result.boundary_offsets[1:])]


def check(topology):
    h=topology.halfedges
    o=topology.boundary_offsets
    boundary=topology.boundary_halfedges
    paired=h[:,5]>=0
    np.testing.assert_array_equal(h[h[paired,5],5],np.flatnonzero(paired))
    np.testing.assert_array_equal(h[h[paired,5],:2],h[paired,1::-1])
    np.testing.assert_array_equal(h[h[:,6],0],h[:,1])
    np.testing.assert_array_equal(h[h[:,6],3],h[:,3])
    np.testing.assert_array_equal(np.sort(boundary),np.flatnonzero(~paired))
    for c,a,b in zip(topology.boundary_components,o[:-1],o[1:]):
        cycle=boundary[a:b]
        np.testing.assert_array_equal(h[cycle,1],h[np.roll(cycle,-1),0])
        np.testing.assert_array_equal(h[cycle,4],np.full(len(cycle),c))
    for c,v in enumerate(topology.components):
        assert v[0]-v[1]+v[2]==v[4]==2-v[3]-2*v[5]
        assert v[3]==np.count_nonzero(topology.boundary_components==c)


def test_unpaired_quad_is_disk_and_keeps_original_side_order():
    r=analyze_polygon_edge_gluings([4])
    check(r)
    np.testing.assert_array_equal(r.components,[[4,4,1,1,1,0]])
    np.testing.assert_array_equal(r.halfedges[:,0],np.arange(4))
    assert boundary_lists(r)==[[0,1,2,3]]


def test_two_triangles_glued_on_one_edge_is_disk():
    r=analyze_polygon_edge_gluings([3,3],[[1,4]])
    check(r)
    np.testing.assert_array_equal(r.components,[[4,5,2,1,1,0]])
    assert len(boundary_lists(r)[0])==4


def test_two_triangles_glued_all_edges_form_two_face_sphere():
    r=analyze_polygon_edge_gluings([3,3],[[0,5],[1,4],[2,3]])
    check(r)
    np.testing.assert_array_equal(r.components,[[3,3,2,0,2,0]])
    assert boundary_lists(r)==[]


def test_single_square_oppositely_sewn_defines_torus():
    r=analyze_polygon_edge_gluings([4],[[0,2],[1,3]])
    check(r)
    np.testing.assert_array_equal(r.components,[[1,2,1,0,0,1]])
    assert np.all(r.halfedges[:,:2]==0)


def test_oriented_octagon_genus_two_and_side_pair_order_determinism():
    all_pairs=np.array([[0,2],[1,3],[4,6],[5,7]])
    r=analyze_polygon_edge_gluings([8],all_pairs)
    reverse=analyze_polygon_edge_gluings([8],all_pairs[::-1,::-1])
    check(r)
    np.testing.assert_array_equal(r.components,[[1,4,1,0,-2,2]])
    for u,v in zip(r,reverse):
        np.testing.assert_array_equal(u,v)


def test_annulus_and_disconnected_disk():
    r=analyze_polygon_edge_gluings([4,3],[[0,2]])
    check(r)
    np.testing.assert_array_equal(r.components,[[2,3,1,2,0,0],[3,3,1,1,1,0]])
    assert boundary_lists(r)==[[1],[3],[4,5,6]]


def test_punctured_torus_from_hexagon():
    r=analyze_polygon_edge_gluings([6],[[0,2],[1,3]])
    check(r)
    np.testing.assert_array_equal(r.components,[[2,4,1,1,-1,1]])
    assert boundary_lists(r)==[[4,5]]


def test_no_charts_has_empty_valid_topology():
    r=analyze_polygon_edge_gluings([],[])
    check(r)
    assert r.halfedges.shape==(0,7) and r.components.shape==(0,6)
    np.testing.assert_array_equal(r.boundary_offsets,[0])


@pytest.mark.parametrize("counts,pairs",[
    ([2],None),([3],[[0,0]]),([3,3],[[0,3],[0,4]]),([3],[[0,3]]),
    ([4],[[0,-1]]),([4.0],None),([3],[[0.0,1.0]]),([[3]],None),
    ([4],[[2,3,4]]),([2**31],None),([5_000_001],None),([4],[[0,2**37]]),
])
def test_invalid_noninteger_and_unsafe_pairings(counts,pairs):
    with pytest.raises(ValueError):
        analyze_polygon_edge_gluings(counts,pairs)


def test_tetrahedral_sphere_and_face_provenance():
    faces=[[0,2,1],[0,1,3],[1,2,3],[2,0,3]]
    edge={}
    pairs=[]
    for f,p in enumerate(faces):
        for k,(a,b) in enumerate(zip(p,p[1:]+p[:1])):
            if (b,a) in edge:
                pairs.append([3*f+k,edge.pop((b,a))])
            else:
                edge[a,b]=3*f+k
    assert not edge
    r=analyze_polygon_edge_gluings([3]*4,pairs)
    check(r)
    np.testing.assert_array_equal(r.components,[[4,6,4,0,2,0]])
    np.testing.assert_array_equal(r.halfedges[:,3],np.repeat(np.arange(4),3))
