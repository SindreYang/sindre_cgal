import numpy as np
import pytest

from compas_cgal.planar_segments import split_segments_at_intersections
from compas_cgal.segment_arrangement import SegmentArrangement2


def ring(points):
    a = np.asarray(points)
    return np.stack([a, np.roll(a,-1,axis=0)],axis=1)


def located(arr, xy):
    di, off, ids=arr.locate(xy)
    return di, [ids[a:b].tolist() for a,b in zip(off[:-1],off[1:])]


def check_dcel(g, components):
    h=g.halfedges
    ii=np.arange(len(h))
    np.testing.assert_array_equal(h[h[:,2],2],ii)
    np.testing.assert_array_equal(h[h[:,2],:2],h[:,[1,0]])
    np.testing.assert_array_equal(h[h[:,3],4],ii)
    np.testing.assert_array_equal(h[h[:,4],3],ii)
    np.testing.assert_array_equal(h[h[:,3],0],h[:,1])
    np.testing.assert_array_equal(h[h[:,3],5],h[:,5])
    assert len(g.vertices)-len(h)//2+g.face_count == 1+components
    np.testing.assert_array_equal(np.sort(g.cycle_halfedges),ii)
    for (face,inner),a,b in zip(g.cycle_info,g.cycle_offsets[:-1],g.cycle_offsets[1:]):
        cycle=g.cycle_halfedges[a:b]
        np.testing.assert_array_equal(h[cycle,3],np.roll(cycle,-1))
        np.testing.assert_array_equal(h[cycle,5],np.full(len(cycle),face))
        assert inner in (0,1)


def test_crossings_overlaps_reverse_duplicates_and_source_tracking():
    s=np.array([[[0,0],[4,0]],[[3,0],[1,0]],[[2,-1],[2,1]],[[4,0],[0,0]]])
    a=SegmentArrangement2(s)
    g=a.get_geometry()
    check_dcel(g,1)
    assert g.face_count == 1
    di, src=located(a,[[.5,0],[1.5,0],[2.,0],[2.,.5],[4.,0],[5.,5.]])
    np.testing.assert_array_equal(di[:,0],[1,1,0,1,0,2])
    assert src==[[0,3],[0,1,3],[0,1,2,3],[2],[0,3],[]]
    for (d,index), ids in zip(di,src):
        if d==1:
            start,end=g.edge_source_offsets[index:index+2]
            assert g.edge_sources[start:end].tolist()==ids
    native = g.vertices[g.halfedges[::2,:2]]
    sweep = split_segments_at_intersections(s)
    assert set(map(tuple,native.reshape(-1,4)))==set(map(tuple,sweep.reshape(-1,4)))


def test_nested_disconnected_loops_holes_and_external_component():
    s=np.concatenate([ring([[0,0],[8,0],[8,8],[0,8]]),
                      ring([[2,2],[6,2],[6,6],[2,6]]),
                      ring([[3,3],[5,3],[5,5],[3,5]]),
                      ring([[10,0],[12,0],[12,2],[10,2]])])
    a=SegmentArrangement2(s)
    g=a.get_geometry()
    check_dcel(g,4)
    assert g.face_count==5
    di,src=located(a,[[-1,-1],[1,1],[2.5,2.5],[4,4],[11,1],[6,4],[2,2]])
    assert di[0,1]==0 and len(set(di[:5,1]))==5
    np.testing.assert_array_equal(di[:,0],[2,2,2,2,2,1,0])
    assert src[5]==[5] and src[6]==[4,7]
    for face, expected in zip(di[:5,1],[[1,1],[0,1],[0,1],[0],[0]]):
        assert sorted(g.cycle_info[g.cycle_info[:,0]==face,1].tolist()) == expected


def test_dangling_edges_survive_without_extra_faces():
    s=np.concatenate([ring([[0,0],[4,0],[4,4],[0,4]]),[[[2,0],[2,2]],[[10,0],[11,0]]]])
    arrangement=SegmentArrangement2(s)
    g=arrangement.get_geometry()
    check_dcel(g,2)
    assert g.face_count==2
    di,src=located(arrangement,[[2,1],[1,1],[3,1],[10.5,0],[10.5,1]])
    inner_id=di[1,1]
    assert inner_id==di[2,1] and src[0]==[4]
    antennas=2*di[[0,3],1]
    assert g.halfedges[antennas,5].tolist()==[inner_id,0]
    np.testing.assert_array_equal(g.halfedges[antennas,5],g.halfedges[antennas+1,5])


def test_empty_arrangement_has_unbounded_face_and_no_edges():
    arr=SegmentArrangement2(np.empty((0,2,2)))
    g=arr.get_geometry()
    check_dcel(g,0)
    assert g.vertices.shape==(0,2) and g.halfedges.shape==(0,6) and g.face_count==1
    d,src=located(arr,[[1,1]])
    assert d.tolist()==[[2,0]] and src==[[]]


@pytest.mark.parametrize("bad", [[[0,0],[1,1]], [[[0,0],[0,0]]], [[[0,0],[np.nan,1]]]])
def test_invalid_input(bad):
    with pytest.raises(ValueError):
        SegmentArrangement2(bad)
    arr=SegmentArrangement2(np.empty((0,2,2)))
    with pytest.raises(ValueError):
        arr.locate([[0,np.nan]])


def test_grid_topology_and_pair_provenance():
    n=13
    s=np.array([[[0,i],[n-1,i]] for i in range(n)]+[[[j,0],[j,n-1]] for j in range(n)])
    a=SegmentArrangement2(s)
    g=a.get_geometry()
    check_dcel(g,1)
    assert len(g.vertices)==n*n and len(g.halfedges)==4*n*(n-1)
    assert g.face_count==(n-1)**2+1
    q=[[0.,0.],[7.,4.],[3.5,6.],[6.,3.5],[.5,.5],[n-1.5,n-1.5]]
    d,sources=located(a,q)
    np.testing.assert_array_equal(d[:,0],[0,0,1,1,2,2])
    assert sources==[[0,n],[4,n+7],[6],[n+6],[],[]]
    assert d[-1,1]!=d[-2,1]
