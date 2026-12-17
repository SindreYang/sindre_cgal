import numpy as np
import pytest

from sindre_cgal.pointset_scales import get_average_point_spacing, get_global_point_scales, get_local_point_scales


@pytest.mark.parametrize("dimension", [2,3])
def test_average_native_spacing_matches_direct_mean(dimension):
    p=np.random.default_rng(880).random((32,dimension))
    k=5
    distance=np.linalg.norm(p[:,None]-p[None],axis=-1)
    direct=np.sort(distance,axis=-1)[:,:k+1].mean()
    assert get_average_point_spacing(p,k)==pytest.approx(direct)
    assert get_average_point_spacing(np.zeros_like(p),k)==0


@pytest.mark.parametrize("dimension", [2,3])
def test_local_scale_recovery_transform_and_subquery(dimension):
    rng=np.random.default_rng(15)
    p=rng.integers(-512,512,(75,dimension)).astype(float)/64
    q=p[[4,27,51]]
    k,r=get_local_point_scales(p)
    ks,rs=get_local_point_scales(p,q)
    np.testing.assert_array_equal(ks,k[[4,27,51]])
    np.testing.assert_allclose(rs,r[[4,27,51]],rtol=1e-13)
    assert np.all(k>=6) and np.all(r>0)
    transformed_k, transformed_r=get_local_point_scales(32*p+16,32*q+16)
    np.testing.assert_array_equal(transformed_k,ks)
    np.testing.assert_allclose(transformed_r/32,rs,rtol=1e-13)


@pytest.mark.parametrize("dimension", [2,3])
def test_dense_cluster_returns_smaller_scales(dimension):
    rng=np.random.default_rng(7)
    p1=rng.uniform(-.05,.05,(40,dimension))
    p2=rng.uniform(-1,1,(40,dimension))+30
    _,radius=get_local_point_scales(np.vstack([p1,p2]), np.array([np.zeros(dimension),np.full(dimension,30)]))
    assert radius[0]<radius[1]/10


def test_empty_queries():
    k,r=get_local_point_scales(np.random.default_rng(2).random((18,2)),np.empty((0,2)))
    assert k.shape==r.shape==(0,)


@pytest.mark.parametrize("p,q",[(np.zeros((5,2)),None),(np.zeros((8,2)),None),
                                  (np.full((8,3),np.nan),None),
                                  (np.random.default_rng(2).random((10,3)),[[0,0]])])
def test_invalid_local_inputs(p,q):
    with pytest.raises(ValueError):
        get_local_point_scales(p,q)


@pytest.mark.parametrize("k",[0,1,10])
def test_invalid_k(k):
    with pytest.raises(ValueError):
        get_average_point_spacing(np.arange(20).reshape(10,2),k)


@pytest.mark.parametrize("dimension", [2, 3])
@pytest.mark.parametrize("count", [42,43])
def test_global_scale_is_upper_median_of_local_scales(dimension, count):
    points = np.random.default_rng(820).random((count,dimension))
    local_k, local_r = get_local_point_scales(points)
    k, r = get_global_point_scales(points)
    assert k == sorted(local_k)[count // 2]
    assert r == pytest.approx(sorted(local_r)[count // 2])
    transformed_k, transformed_r = get_global_point_scales(points*16+2)
    assert transformed_k == k
    assert transformed_r == pytest.approx(r*16)


def test_global_scale_rejects_no_usable_extent():
    with pytest.raises(ValueError):
        get_global_point_scales(np.zeros((12,3)))
