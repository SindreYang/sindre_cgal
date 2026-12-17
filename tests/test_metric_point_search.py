import numpy as np
import pytest

from sindre_cgal.point_metrics import MetricPointKDTree


@pytest.mark.parametrize("dimension,order",[(1,1.0),(2,1.0),(3,2.0),(4,3.14),(16,8.0),(32,2.0)])
@pytest.mark.parametrize("farthest",[False,True])
def test_weighted_minkowski_matches_brute_force(dimension,order,farthest):
    rng=np.random.default_rng(42)
    p=rng.normal(size=(94,dimension))
    q=rng.normal(size=(4,dimension))
    w=rng.uniform(.25,1.5,size=dimension)
    tree=MetricPointKDTree(p)
    ids,distance=tree.get_neighbors(q,7,order=order,weights=w,farthest=farthest)
    ref=(np.abs(q[:,None,:]-p[None,:,:])**order*w).sum(axis=2)**(1/order)
    expected=np.argsort(-ref if farthest else ref,axis=1,kind="stable")[:,:7]
    np.testing.assert_array_equal(ids,expected)
    np.testing.assert_allclose(distance,np.take_along_axis(ref,expected,axis=1),rtol=5e-14)


def test_reusable_tree_changes_neighbor_for_different_metrics():
    tree=MetricPointKDTree([[0,3],[2,2],[0,3]])
    ids,dist=tree.get_neighbors([[0,0]],2,order=1)
    assert ids.tolist()==[[0,2]]
    assert dist.tolist()==[[3,3]]
    ids,dist=tree.get_neighbors([[0,0]],1)
    assert ids.tolist()==[[1]]
    np.testing.assert_allclose(dist,[[2**1.5]])


@pytest.mark.parametrize("farthest",[False,True])
def test_box_manhattan_neighbor_handles_boundary_and_degenerate_axis(farthest):
    rng=np.random.default_rng(932)
    points=rng.integers(-8,9,size=(100,4))
    lo=np.array([[0,1,2,0],[-3,-2,0,-1]])
    hi=np.array([[3,1,4,1],[-1,1,2,3]])
    tree=MetricPointKDTree(points)
    ids,dist=tree.get_box_neighbors(lo,hi,18,farthest=farthest)
    ref=np.maximum(0,np.maximum(lo[:,None,:]-points,points-hi[:,None,:])).sum(axis=2)
    expected=np.argsort(-ref if farthest else ref,axis=1,kind="stable")[:,:18]
    np.testing.assert_array_equal(ids,expected)
    np.testing.assert_array_equal(dist,np.take_along_axis(ref,expected,axis=1))


@pytest.mark.parametrize("farthest",[False,True])
def test_sphere_scores_do_not_treat_interior_points_as_set_distance(farthest):
    rng=np.random.default_rng(887)
    points=rng.integers(-8,9,size=(100,5))
    centers=np.array([[0,0,0,0,0],[2,-1,3,1,0],[3,1,0,-2,0]])
    radii=np.array([9.,2.,0.])
    tree=MetricPointKDTree(points)
    ids,score=tree.get_sphere_neighbors(centers,radii,20,farthest=farthest)
    ref=np.maximum(0,((points-centers[:,None,:])**2).sum(axis=2)-radii[:,None]**2)
    expected=np.argsort(-ref if farthest else ref,axis=1,kind="stable")[:,:20]
    np.testing.assert_array_equal(ids,expected)
    np.testing.assert_array_equal(score,np.take_along_axis(ref,expected,axis=1))


def test_invalid_metric_queries_and_empty_inputs():
    index=MetricPointKDTree(np.empty((0,4)))
    ids,scores=index.get_neighbors([[0,0,0,0]],10)
    assert ids.shape==(1,0) and scores.shape==(1,0)
    with pytest.raises(ValueError,match="order"):
        index.get_neighbors([[0,0,0,0]],10,order=np.inf)
    with pytest.raises(ValueError,match="weight"):
        index.get_neighbors([[0,0,0,0]],10,weights=[1,1,0,1])
    with pytest.raises(ValueError,match="ordered"):
        index.get_box_neighbors([[1,0,0,0]],[[0,0,0,0]],2)
    with pytest.raises(ValueError,match="radius"):
        index.get_sphere_neighbors([[0,0,0,0]],[-1],10)
    with pytest.raises(ValueError,match="Rescale"):
        MetricPointKDTree([[1e-100,0]])
