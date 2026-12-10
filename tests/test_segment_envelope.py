import numpy as np
import pytest

from sindre_cgal.segment_envelope import get_segment_envelope


def source_list(offsets, ids, i):
    return ids[offsets[i]:offsets[i+1]]


@pytest.mark.parametrize("side", ["lower", "upper"])
def test_cross_and_coincident_sources(side):
    lines = [[[0,0],[2,2]],[[0,2],[2,0]],[[2,2],[0,0]]]
    e, v, eo, ei, vo, vi = get_segment_envelope(lines, side=side)
    np.testing.assert_array_equal(v[:,0],[0,1,2])
    np.testing.assert_array_equal(v[:,1],[0,1,0] if side=="lower" else [2,1,2])
    np.testing.assert_array_equal(source_list(eo,ei,0),[0,2] if side=="lower" else [1])
    np.testing.assert_array_equal(source_list(eo,ei,1),[1] if side=="lower" else [0,2])
    np.testing.assert_array_equal(source_list(vo,vi,1),[0,1,2])
    np.testing.assert_array_equal(e[:,0,0],[0,1])


def test_vertical_event_jump_and_gap():
    e,v,eo,ei,vo,vi=get_segment_envelope([
        [[0,3],[2,3]], [[1,2],[1,-2]], [[4,8],[5,6]], [[3,-7],[3,-3]],
    ])
    np.testing.assert_array_equal(e,[[[0,3],[1,3]],[[1,3],[2,3]],[[4,8],[5,6]]])
    np.testing.assert_array_equal(v,[[0,3],[1,-2],[2,3],[3,-7],[4,8],[5,6]])
    np.testing.assert_array_equal(ei,[0,0,2])
    np.testing.assert_array_equal(source_list(vo,vi,3),[3])


@pytest.mark.parametrize("side", ["lower", "upper"])
def test_matches_direct_envelope_between_events(side):
    rng=np.random.default_rng(44)
    lines=rng.uniform(-4,4,(55,2,2))
    lines=np.take_along_axis(lines, np.argsort(lines[:,:,0],axis=1)[...,None], axis=1)
    edges,_,eo,ei,_,_=get_segment_envelope(lines,side=side)
    for i,(a,b) in enumerate(edges):
        x=(a[0]+b[0])/2
        mask=(lines[:,0,0]<x)&(lines[:,1,0]>x)
        p,q=lines[mask,0],lines[mask,1]
        y=p[:,1]+(q[:,1]-p[:,1])*(x-p[:,0])/(q[:,0]-p[:,0])
        closest=np.argmin(y) if side=="lower" else np.argmax(y)
        assert (a[1]+b[1])/2==pytest.approx(y[closest])
        assert np.flatnonzero(mask)[closest] in source_list(eo,ei,i)


def test_empty_output_shapes():
    e,v,eo,ei,vo,vi=get_segment_envelope(np.empty((0,2,2)))
    assert e.shape==(0,2,2) and v.shape==(0,2) and not len(ei) and not len(vi)
    np.testing.assert_array_equal(eo,[0])
    np.testing.assert_array_equal(vo,[0])


@pytest.mark.parametrize("values,side", [
    ([[1,2]],"lower"),([[[1,1],[1,1]]],"lower"),([[[np.nan,0],[1,1]]],"upper"),([[[0,0],[1,1]]],"other"),
])
def test_invalid_input(values, side):
    with pytest.raises(ValueError):
        get_segment_envelope(values,side=side)
