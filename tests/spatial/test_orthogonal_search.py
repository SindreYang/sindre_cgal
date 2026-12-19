import numpy as np
import pytest

from sindre_cgal.orthogonal_search import OrthogonalSearchIndex


def test_range_half_open_and_duplicate_rows():
    points=[[0,0],[1,0],[0,0],[2,1],[1,2]]
    idx=OrthogonalSearchIndex(points)
    assert idx.get_window_matches([0,0],[2,2]).tolist()==[0,1,2]
    assert idx.get_window_enclosing([1,0],[2,1]).tolist()==[1]
    assert not idx.get_window_matches([0,1],[0,3]).size


def test_segment_intersection_vs_enclosure_boundary():
    idx=OrthogonalSearchIndex([[1,5],[2,7],[6,9],[1,3]],[[2,7],[3,8],[9,13],[3,9]])
    assert idx.get_window_matches([3,6],[7,12]).tolist()==[2]
    assert idx.get_window_matches([2,6],[7,10]).tolist()==[1,2,3]
    assert idx.get_window_enclosing([6,10],[7,11]).tolist()==[2]
    assert idx.get_window_enclosing([2,6],[7,10]).tolist()==[]
    assert idx.get_window_matches([9,0],[12,12]).tolist()==[]


@pytest.mark.parametrize("dimension,segment_axes",[(1,(True,)),(2,(True,True)),
                          (3,(False,True,False)),(3,(True,False,True)),
                          (3,(False,False,False)),(3,(True,True,True))])
def test_orthogonal_results_match_reference_across_random_repeated_queries(dimension,segment_axes):
    rng=np.random.default_rng(67922)
    low=rng.integers(-5,5,size=(52,dimension))
    is_segment=np.array(segment_axes)
    high=low+rng.integers(1,7,size=low.shape)*is_segment
    modes=tuple("interval" if s else "point" for s in segment_axes)
    idx=OrthogonalSearchIndex(low,high,axes=modes)
    for a in rng.integers(-8,8,size=(23,dimension)):
        b=a+rng.integers(1,7,size=dimension)
        points=(low>=a)&(low<b)
        crossing=(low<b)&(high>a)
        enclosing=(low<=a)&(high>=b)
        hit=np.flatnonzero(np.where(is_segment,crossing,points).all(axis=1))
        full=np.flatnonzero(np.where(is_segment,enclosing,points).all(axis=1))
        np.testing.assert_array_equal(idx.get_window_matches(a,b),hit)
        np.testing.assert_array_equal(idx.get_window_enclosing(a,b),full)


def test_mixed_axis_enclosure_never_substitutes_intersection():
    idx=OrthogonalSearchIndex([[0,0,4],[1,1,4],[1,-1,4]],
                              [[0,2,4],[1,3,4],[1,7,4]],
                              axes=["point","interval","point"])
    assert idx.get_window_matches([0,1,4],[2,4,5]).tolist()==[0,1,2]
    assert idx.get_window_enclosing([0,1,4],[2,4,5]).tolist()==[2]


def test_orthogonal_empty_or_invalid_input():
    empty=OrthogonalSearchIndex(np.empty((0,2)))
    assert empty.get_window_matches([0,0],[1,1]).tolist()==[]
    with pytest.raises(ValueError,match="positive width"):
        OrthogonalSearchIndex([[4]],[[4]])
    with pytest.raises(ValueError,match="ordered"):
        empty.get_window_enclosing([1,0],[0,0])
