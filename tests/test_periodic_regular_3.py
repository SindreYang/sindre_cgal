"""三维周期正则剖分：幂球、整数缝合、体积及隐藏点追溯。"""
from collections import Counter
from fractions import Fraction
from itertools import combinations

import numpy as np
import pytest

from compas_cgal.periodic_regular import get_periodic_regular_triangulation


def _key(row, off):
    canonical=off-off.min(axis=0)
    return tuple(sorted((int(i),int(x),int(y),int(z)) for i,(x,y,z) in zip(row,canonical)))


def _check(points,weights,output,period=1.,origin=(0,0,0)):
    tet,off,rep,hidden=output
    assert tet.dtype==np.int32 and off.dtype==np.int32
    assert off.shape==(len(tet),4,3) and tet.shape==(len(tet),4)
    assert rep.shape==hidden.shape==(len(points),) and hidden.dtype==bool
    assert np.intersect1d(tet,np.flatnonzero(hidden)).size==0
    np.testing.assert_array_equal(np.unique(tet),np.flatnonzero(~hidden))
    assert set(np.unique(rep[tet]))==set(np.unique(tet))
    assert np.any(off!=0)
    labels=Counter()
    uniq=set()
    for v,o in zip(tet,off):
        key=_key(v,o)
        assert key not in uniq
        uniq.add(key)
        for facet in combinations(range(4),3):
            ndx=list(facet)
            labels[_key(v[ndx],o[ndx])]+=1
    assert set(labels.values())=={2}

    p=(np.asarray(points)-origin)/period
    w=np.asarray(weights)/period**2
    geo=p[tet]+off
    delta=geo[:,1:]-geo[:,:1]
    det=np.linalg.det(delta)
    assert np.all(det>0) and det.sum()/6==pytest.approx(1.,abs=1.e-10)
    # 解加权等幂中心，逐站点检查其最近周期副本都未进入该幂球。
    shifted=(geo**2).sum(-1)-w[tet]
    c=np.linalg.solve(2*delta,(shifted[:,1:]-shifted[:,:1])[...,None]).squeeze(-1)
    sphere_power=((c-geo[:,0])**2).sum(-1)-w[tet[:,0]]
    nearest=(p[None,:,:]-c[:,None,:]+.5)%1.-.5
    candidate_power=(nearest**2).sum(-1)-w[None,:]
    assert np.min(candidate_power-sphere_power[:,None])>=-5e-10


def test_native_hidden_sites_and_coincident_representative_recovery():
    # 基于固定 CGAL 官方 p3rt3_hidden_points.cpp 的周期隐藏点样本。
    x=np.array([[.1,.1,.1],[.9,.1,.1],[.1,.91,.1],[.1,.1,.89],[.101,.101,.101],
                [.1,.1,.1],[.1,.1,.1]])
    w=np.array([.01,.01,.01,.01,.001,.009,.01])
    result=get_periodic_regular_triangulation(x,w)
    _check(x,w,result)
    np.testing.assert_array_equal(result[2],[0,1,2,3,4,0,0])
    np.testing.assert_array_equal(result[3],[False,False,False,False,True,True,True])


def test_later_heavier_site_wins_but_equal_weight_keeps_first():
    x=np.array([[.17,.35,.21],[.17,.35,.21],[.17,.35,.21],[.82,.72,.65]])
    w=np.array([.001,.008,.008,.003])
    result=get_periodic_regular_triangulation(x,w)
    _check(x,w,result)
    np.testing.assert_array_equal(result[2],[1,1,1,3])
    np.testing.assert_array_equal(result[3],[True,False,True,False])


def test_scaled_translated_weighted_cell_power_geometry():
    rng=np.random.default_rng(224)
    origin=np.array([-3.5,5.,.25])
    period=3.
    x=rng.uniform(.02,.98,(17,3))*period+origin
    w=rng.uniform(0,.010,17)*period**2
    result=get_periodic_regular_triangulation(x,w,origin=origin,period=period)
    _check(x,w,result,origin=origin,period=period)


def test_all_zero_weights_agree_with_unweighted_periodic_volume_and_density():
    from compas_cgal.point_geometry import get_periodic_delaunay

    x=np.random.default_rng(18).uniform(.03,.97,(18,3))
    w=np.zeros(len(x))
    weighted=get_periodic_regular_triangulation(x,w)
    _check(x,w,weighted)
    plain,offset=get_periodic_delaunay(x)
    p=x[plain]+offset
    assert np.linalg.det(p[:,1:]-p[:,:1]).sum()/6==pytest.approx(1.,abs=1.e-10)
    np.testing.assert_array_equal(np.unique(plain),np.flatnonzero(~weighted[3]))
    np.testing.assert_array_equal(weighted[2],np.arange(len(x)))


def test_exact_weight_cutoff_avoids_rounding_in_period_square():
    period=.3
    exact=Fraction(period)**2/64
    rounded=float(exact)
    below=np.nextafter(rounded,-np.inf)
    above=np.nextafter(rounded,np.inf)
    assert Fraction(below)<exact<Fraction(above)
    x=[[0,0,0],[.1,.12,.14]]
    get_periodic_regular_triangulation(x,[below,0],period=period)
    with pytest.raises(ValueError,match="weight"):
        get_periodic_regular_triangulation(x,[above,0],period=period)


@pytest.mark.parametrize("sample,weights,kwargs,msg",[
    ([],[],{},"points"),
    ([[0,0]], [0],{},"points"),
    ([[0,0,0]],[0,0],{},"weights"),
    ([[0,0,0]],[np.nan],{},"finite"),
    ([[0,0,0]],[-1e-300],{},"weight"),
    ([[0,0,0]],[1/64],{},"weight"),
    ([[0,0,0]], [np.inf],{},"finite"),
    ([[1,0,0]],[0],{},"half-open"),
    ([[-1e-12,0,0]],[0],{},"half-open"),
    ([[np.inf,0,0]],[0],{},"finite"),
    ([[0,0,0]],[0],{"origin":[0,0]},"origin"),
    ([[0,0,0]],[0],{"period":0},"period"),
    ([[0,0,0]],[0],{"period":np.nan},"period"),
])
def test_invalid_sites(sample,weights,kwargs,msg):
    with pytest.raises(ValueError,match=msg):
        get_periodic_regular_triangulation(sample,weights,**kwargs)
