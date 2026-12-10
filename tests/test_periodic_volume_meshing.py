"""验证周期性偏移、材料及界面，覆盖闭合周期单元体积。"""
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np
import pytest

from compas_cgal.periodic_volume_meshing import generate_periodic_volume_mesh


def _sphere(n=18, radius=.245, center=(.96,.45,.64)):
    x = np.indices((n,n,n), dtype=float) / n
    p = np.asarray(center).reshape(3,1,1,1)
    delta = (x-p+.5)%1-.5
    return np.sum(delta*delta,axis=0)-radius*radius


def _key(row, offsets):
    values = offsets-offsets.min(axis=0)
    return tuple(sorted((int(i),int(x),int(y),int(z)) for i,(x,y,z) in zip(row,values)))


def _measure(result, both):
    v,t,off,m,f,fo,p = result
    assert v.shape==(len(v),3) and t.shape==(len(t),4)
    assert f.shape==(len(f),3) and off.shape==(len(t),4,3) and fo.shape==(len(f),3,3)
    assert v.dtype==np.float64 and f.dtype==t.dtype==off.dtype==fo.dtype==np.int32
    assert np.isfinite(v).all() and np.all((v>=0) & (v<1))
    assert np.any(off!=0) and np.any(fo!=0)
    assert np.all((off>=0)&(off<=1)) and np.all((fo>=0)&(fo<=1))
    assert set(m)==({1,2} if both else {1})
    assert np.all(p==([1,2] if both else [1,0]))
    corners = v[t]+off
    determinants = np.linalg.det(corners[:,1:]-corners[:,:1])
    assert np.all(determinants>-1e-15)
    dv = determinants/6
    occ=defaultdict(list)
    cell_keys=set()
    for row,o,material in zip(t,off,m):
        key=_key(row,o)
        assert key not in cell_keys
        cell_keys.add(key)
        for triple in combinations(range(4),3):
            local=list(triple)
            occ[_key(row[local],o[local])].append(material)
    assert set(map(len,occ.values())) == ({2} if both else {1,2})
    fk=[_key(row,o) for row,o in zip(f,fo)]
    assert len(set(fk))==len(f)
    cold=[1,2] if both else [1]
    assert set(fk)=={k for k,adj in occ.items() if sorted(adj)==cold}
    return dv[m==1].sum(), dv.sum()


def test_sphere_crosses_seam_with_conserved_two_material_volume():
    out = generate_periodic_volume_mesh(_sphere(),cell_size=.10,facet_size=.075, facet_distance=.006)
    body,total=_measure(out,True)
    assert total==pytest.approx(1.,abs=1e-10)
    expected=4*np.pi*.245**3/3
    assert body==pytest.approx(expected,abs=.009)


def test_negative_material_only_and_refining():
    sphere=_sphere(n=20)
    coarse=generate_periodic_volume_mesh(sphere,cell_size=.13,facet_size=.095,facet_distance=.01,mesh_both=False)
    fine=generate_periodic_volume_mesh(sphere,cell_size=.08,facet_size=.058,facet_distance=.004,mesh_both=False)
    c,total=_measure(coarse,False)
    d,fine_total=_measure(fine,False)
    expected=4*np.pi*.245**3/3
    assert c==total and d==fine_total
    assert len(fine[1])>len(coarse[1])
    assert abs(d-expected)<abs(c-expected)
    assert d==pytest.approx(expected,abs=.007)


@pytest.mark.parametrize("values,level", [
    (np.ones((4,4)),0), (np.ones((3,4,4)),0),
    (np.ones((4,4,4)),0), (np.full((4,4,4),np.nan),0), (_sphere(),2),
    (_sphere(),np.inf),
])
def test_invalid_grid_or_level(values,level):
    with pytest.raises(ValueError,match="grid"):
        generate_periodic_volume_mesh(values,level=level,cell_size=.1)


@pytest.mark.parametrize("kwargs", [
    {"cell_size":0}, {"facet_distance":np.nan}, {"facet_size":1.1}, {"facet_angle":31},
    {"cell_radius_edge_ratio":1}, {"max_vertices":1},
])
def test_bad_refinement_settings(kwargs):
    with pytest.raises(ValueError,match="criteria"):
        generate_periodic_volume_mesh(_sphere(),**({"cell_size":.1}|kwargs))


def test_budget_is_enforced_with_no_partial_mesh():
    with pytest.raises(RuntimeError,match="vertices|budget"):
        generate_periodic_volume_mesh(_sphere(),cell_size=.05,max_vertices=64)
