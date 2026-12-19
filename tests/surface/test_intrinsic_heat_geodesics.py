"""内蕴 Delaunay 热法：独立源策略与半平面解析验证。"""

from pathlib import Path

import numpy as np
import pytest

from sindre_cgal.intrinsic_geodesics import (
    get_intrinsic_heat_geodesic_distances,
)


def sheared_grid(nx=43, ny=41, *, flipped=False):
    """原长对角线在此偏斜平面网格上违反内蕴 Delaunay。"""
    x, y = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    v = np.column_stack((x.ravel()+.8*y.ravel(), y.ravel(), np.zeros(x.size)))
    a = np.arange(x.size).reshape(nx,ny)[:-1,:-1].ravel()
    if flipped:
        f = np.vstack((np.column_stack((a,a+ny,a+1)), np.column_stack((a+ny,a+ny+1,a+1))))
    else:
        f = np.vstack((np.column_stack((a,a+ny,a+ny+1)), np.column_stack((a,a+ny+1,a+1))))
    return v, f


def test_non_delaunay_planar_grid_single_source():
    mesh = sheared_grid()
    src = (43//2)*41+41//2
    d = get_intrinsic_heat_geodesic_distances(mesh, src)
    expected = np.linalg.norm(mesh[0]-mesh[0][src], axis=1)
    mask = expected>2
    assert np.mean(np.abs(d[mask]-expected[mask])/expected[mask]) < .035
    assert d[src] == 0 and np.all(d[mask]>0)
    flipped = get_intrinsic_heat_geodesic_distances(sheared_grid(flipped=True), src)
    np.testing.assert_allclose(d, flipped, rtol=4e-5, atol=4e-6)


def test_multisource_equals_min_of_independent_source_fields():
    mesh = sheared_grid(22,19)
    source = [83,189,317]
    actual = get_intrinsic_heat_geodesic_distances(mesh, source + [source[0]])
    expected = np.minimum.reduce([get_intrinsic_heat_geodesic_distances(mesh, s) for s in source])
    np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=1e-13)
    np.testing.assert_array_equal(np.flatnonzero(actual==0), source)


def test_star_disk_does_not_fold_multisource_field():
    # CGAL 6.2.1 联合多源模式在原反例均值约 0.54，83% 低于 0.75×真实近带距离。
    path = Path(__file__).resolve().parents[2]/"data"/"flat_star_disk_irregular_rim.off"
    with path.open() as stream:
        rows = (s.partition("#")[0].strip() for s in stream)
        rows = (s for s in rows if s)
        assert next(rows)=="OFF"
        n,m,_ = map(int,next(rows).split())
        v = np.array([list(map(float,next(rows).split())) for _ in range(n)])
        f = np.array([list(map(int,next(rows).split()))[1:] for _ in range(m)], dtype=np.int32)
    edges = np.sort(np.vstack([f[:, [0,1]],f[:,[1,2]],f[:,[2,0]]]), axis=1)
    edges, count = np.unique(edges, axis=0, return_counts=True)
    sources = np.unique(edges[count==1])
    assert len(sources)==508
    reference = np.concatenate([
        np.linalg.norm(chunk[:,None,:]-v[sources][None,:,:],axis=-1).min(axis=1)
        for chunk in np.array_split(v, 12)
    ])
    h = np.linalg.norm(v[edges[:,0]]-v[edges[:,1]],axis=1).mean()
    band = (reference>2*h)&(reference<6*h)
    assert band.sum()>1000
    d = get_intrinsic_heat_geodesic_distances((v,f), sources)
    np.testing.assert_array_equal(np.flatnonzero(d==0), sources)
    assert .85 < np.mean(d[band]/reference[band]) < 1.15
    assert np.mean(d[band]<.75*reference[band]) < .10


def test_all_sources_and_work_limit():
    mesh = sheared_grid(5,5)
    np.testing.assert_array_equal(
        get_intrinsic_heat_geodesic_distances(mesh,np.arange(len(mesh[0]))), 0,
    )
    mesh = sheared_grid(80,80)
    with pytest.raises(ValueError,match="30 million"):
        get_intrinsic_heat_geodesic_distances(mesh,np.arange(5400))


@pytest.mark.parametrize("case", [
    "empty","negative","outside","float","bool","huge","degenerate","isolated","disconnected",
])
def test_invalid_input(case):
    v,f = sheared_grid(8,8)
    s = [0]
    if case == "empty":
        s=[]
    elif case == "negative":
        s=[-1]
    elif case == "outside":
        s=[len(v)]
    elif case == "float":
        s=[0.]
    elif case == "bool":
        s=[True]
    elif case == "huge":
        s=np.array([2**63],dtype=np.uint64)
    elif case == "degenerate":
        f[0,0]=f[0,1]
    elif case == "isolated":
        v=np.vstack((v,[100,90,10]))
    elif case == "disconnected":
        v,f=np.vstack((v,v+100)),np.vstack((f,f+len(v)))
    with pytest.raises(ValueError):
        get_intrinsic_heat_geodesic_distances((v,f),s)
