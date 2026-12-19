"""固定高维连续 Fréchet 判定与可复用序贯索引。"""
import numpy as np
import pytest

from sindre_cgal.polylines import FrechetCurveIndex, get_frechet_distance_interval, is_frechet_distance_larger


@pytest.mark.parametrize("dimension", [4, 5, 6])
def test_fixed_dimension_translation_exact_threshold_and_interval(dimension):
    a=np.zeros((3,dimension))
    a[:,0]=[0.,.5,1.]
    a[1,1]=.25
    b=a.copy()
    b[:,-1]=.25
    assert is_frechet_distance_larger(a,b,np.nextafter(.25,0.))
    assert not is_frechet_distance_larger(a,b,.25)
    lo,hi=get_frechet_distance_interval(a,b,error=1e-5)
    assert lo<=.25<=hi and hi-lo<=1e-5


def test_high_dimensional_singleton_and_unsupported_dimension():
    a=np.zeros((1,4))
    b=np.vstack((a,a+[0.,0.,0.,2.],a))
    assert is_frechet_distance_larger(a,b,1.0)
    assert not is_frechet_distance_larger(a,b,2.0)
    lo,hi=get_frechet_distance_interval(a,b,error=1e-6)
    assert lo<=2.<=hi and hi-lo<=1e-6
    with pytest.raises(ValueError):
        is_frechet_distance_larger(np.zeros((2,7)),np.zeros((2,7)),1)


@pytest.mark.parametrize("dimension", [2, 3, 4])
def test_sequential_index_includes_threshold_equality_and_original_curve_rows(dimension):
    query=np.zeros((2,dimension))
    query[:,0]=[0.,3.]
    one=query.copy()
    one[:,1]=1.
    two=query.copy()
    two[:,1]=2.
    before=query.copy()
    index=FrechetCurveIndex([two,one,query,one])
    query[0,0]=50.
    assert index.get_close_curves(before,1.).tolist()==[1,2,3]
    assert index.get_close_curves(before,np.nextafter(1.,0.)).tolist()==[2]
    assert index.get_close_curves(before,2.).tolist()==[0,1,2,3]


def test_sequential_index_preserves_fourth_axis_across_tree_branches():
    query = np.zeros((3, 4))
    query[:, 0] = [0., 1., 3.]
    query[1, 2] = .5
    offsets = [height for i in range(1, 13) for height in (i, -i)] + [0]
    # More than one CGAL tree bucket; only the fourth coordinate varies.
    index = FrechetCurveIndex([query + [0., 0., 0., offset] for offset in offsets])
    assert index.get_close_curves(query, 1.).tolist() == [0, 1, 24]
    assert index.get_close_curves(query, np.nextafter(1., 0.)).tolist() == [24]
    assert index.get_close_curves(query, 8.).tolist() == list(range(16)) + [24]


def test_sequential_index_handles_singletons_and_empty():
    a=np.array([[0.,0.],[2.,0.]])
    center=np.array([[1.,0.]])
    index=FrechetCurveIndex([a,center,np.array([[10.,0.]])])
    assert index.get_close_curves(a,1.).tolist()==[0,1]
    assert index.get_close_curves(center,1.).tolist()==[0,1]
    assert index.get_close_curves(center,.99).tolist()==[1]
    ids=FrechetCurveIndex([]).get_close_curves(a,2.)
    assert ids.shape==(0,) and ids.dtype==np.int32


def test_nd_inputs_and_query_validation():
    a=np.zeros((2,4))
    b=np.zeros((2,5))
    with pytest.raises(ValueError):
        get_frechet_distance_interval(a,b,error=1.)
    with pytest.raises(ValueError):
        get_frechet_distance_interval(a,a,error=0.)
    with pytest.raises(ValueError):
        FrechetCurveIndex([a,b])
    with pytest.raises(ValueError):
        FrechetCurveIndex([a]).get_close_curves(b,1.)
    with pytest.raises(ValueError):
        FrechetCurveIndex([a]).get_close_curves(a,-1.)
