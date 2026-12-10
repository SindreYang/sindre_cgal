import numpy as np
import pytest

from sindre_cgal.generalized_polygon_gluings import analyze_generalized_polygon_gluings as glue
from sindre_cgal.polygon_gluings import analyze_polygon_edge_gluings as orientable_glue


def verify(r):
    h=r.halfedges
    paired=h[:,5]>=0
    for i in np.flatnonzero(paired):
        j=h[i,5]
        assert h[j,5]==i and h[j,7]==h[i,7]
        assert h[j,2]==h[i,2]
        np.testing.assert_array_equal(h[i,:2],h[j,:2] if h[i,7] else h[j,1::-1])
    np.testing.assert_array_equal(h[h[:,6],0],h[:,1])
    np.testing.assert_array_equal(np.sort(r.boundary_steps[:,0]),np.flatnonzero(~paired))
    for a,b,c in zip(r.boundary_offsets[:-1],r.boundary_offsets[1:],r.boundary_components):
        s=r.boundary_steps[a:b]
        edge=h[s[:,0],:2]
        right=s[:,1]==1
        start=np.where(right,edge[:,0],edge[:,1])
        end=np.where(right,edge[:,1],edge[:,0])
        np.testing.assert_array_equal(end,np.roll(start,-1))
        np.testing.assert_array_equal(h[s[:,0],4],np.full(len(s),c))
    for i,(v,e,f,b,chi,oriented,g,k) in enumerate(r.components):
        assert chi==v-e+f
        assert b==np.count_nonzero(r.boundary_components==i)
        assert chi==2-b-(2*g if oriented else k)
        assert (g>=0 and k==0) if oriented else (g==-1 and k>0)


def test_official_moebius_square_includes_reverse_boundary_travel():
    r=glue([4],[[0,2]],same_direction=True)
    verify(r)
    np.testing.assert_array_equal(r.components,[[2,3,1,1,0,0,-1,1]])
    np.testing.assert_array_equal(r.boundary_steps,[[1,1],[3,-1]])


def test_klein_bottle_mixed_pairing_flags():
    r=glue([4],[[0,2],[1,3]],same_direction=[True,False])
    verify(r)
    np.testing.assert_array_equal(r.components,[[1,2,1,0,0,0,-1,2]])
    assert r.boundary_steps.shape==(0,2)


def test_projective_plane_with_one_cancelling_pair():
    r=glue([4],[[0,1],[2,3]],same_direction=[True,False])
    verify(r)
    np.testing.assert_array_equal(r.components,[[2,2,1,0,1,0,-1,1]])


def test_same_direction_across_two_faces_does_not_force_nonorientability():
    r=glue([3,3],[[0,3]],same_direction=True)
    verify(r)
    np.testing.assert_array_equal(r.components,[[4,5,2,1,1,1,0,0]])
    assert np.any(r.boundary_steps[:,1]==-1)


@pytest.mark.parametrize("counts,pairs",[
    ([4],[]),([4],[[0,2],[1,3]]),([8],[[0,2],[1,3],[4,6],[5,7]]),
    ([3,3],[[0,5],[1,4],[2,3]]),([4,3],[[0,2]]),
])
def test_orientable_default_agrees_with_combinatorial_map(counts,pairs):
    native=glue(counts,pairs)
    base=orientable_glue(counts,pairs)
    verify(native)
    np.testing.assert_array_equal(native.halfedges[:,:7],base.halfedges)
    np.testing.assert_array_equal(native.components[:,[0,1,2,3,4,6]],base.components)
    np.testing.assert_array_equal(native.components[:,5],np.ones(len(base.components),dtype=int))


def test_disconnected_mobius_and_orientable_components_are_classified_separately():
    r=glue([4,4,4],[[0,2],[4,6],[5,7]],same_direction=[True,False,False])
    verify(r)
    np.testing.assert_array_equal(r.components,[[2,3,1,1,0,0,-1,1],[1,2,1,0,0,1,1,0],[4,4,1,1,1,1,0,0]])


def test_empty_arrays():
    r=glue([],[])
    verify(r)
    assert r.halfedges.shape==(0,8) and r.components.shape==(0,8)
    np.testing.assert_array_equal(r.boundary_offsets,[0])


@pytest.mark.parametrize("sizes,pairs,flags",[
    ([4],[[0,2]],1),([4],[[0,2]],[True,False]),([2],[],False),
    ([4],[[0,2],[1,2]],False),([4],[[0,0]],True),([4],[[0,4]],False),
    ([4],[[0,2**35]],False),([4],[[0.0,2.0]],False),([2500001],[],False),
])
def test_invalid_arguments(sizes,pairs,flags):
    with pytest.raises(ValueError):
        glue(sizes,pairs,same_direction=flags)
