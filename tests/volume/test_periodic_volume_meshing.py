"""验证周期性偏移、材料及界面，覆盖闭合周期单元体积。"""
from collections import defaultdict
from itertools import combinations

import numpy as np
import pytest

from sindre_cgal.periodic_volume_meshing import PeriodicVolumeMesher, generate_periodic_volume_mesh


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


def _measure_materials(result, box, expected):
    """按世界坐标周期恢复体积和每个面的邻接，不依赖输出编号。"""
    v, t, off, materials, f, fo, p = result
    lo, hi = np.asarray(box)
    span = hi-lo
    assert np.all(np.isfinite(v) & (v >= lo) & (v < hi))
    assert off.shape == (len(t),4,3) and fo.shape == (len(f),3,3)
    assert np.all((off >= 0) & (off <= 1)) and np.all((fo >= 0) & (fo <= 1))
    assert set(materials) == expected
    corners = v[t]+off*span
    det = np.linalg.det(corners[:,1:]-corners[:,:1])
    assert (det > 0).all()
    incidence = defaultdict(list)
    keys = set()
    for cell, offsets, material in zip(t,off,materials):
        key = _key(cell, offsets)
        assert key not in keys
        keys.add(key)
        for ids in combinations(range(4),3):
            face = list(ids)
            incidence[_key(cell[face],offsets[face])].append(material)

    patches = {}
    for key, tags in incidence.items():
        assert len(tags) in (1,2)
        if len(tags) == 1:
            patches[key] = (tags[0],0)
        elif tags[0] != tags[1]:
            patches[key] = tuple(sorted(tags))
    assert len(f) == len(patches)
    for face, offsets, pair in zip(f,fo,p):
        assert patches.pop(_key(face,offsets)) == tuple(pair)
    assert not patches
    return {material: det[materials==material].sum()/6. for material in expected}


def test_native_rectangular_period_uses_world_lengths_and_conserves_volume():
    box = np.array([[-.75, 2.0, 1.0],[.25, 2.8125, 2.25]])
    source = _sphere(n=20)
    out = generate_periodic_volume_mesh(source,box=box,cell_size=.115,facet_size=.083,
                                        facet_distance=.006)
    volumes = _measure_materials(out,box,{1,2})
    total = np.prod(box[1]-box[0])
    assert sum(volumes.values()) == pytest.approx(total,abs=1e-9)
    assert volumes[1] == pytest.approx(total*4*np.pi*.245**3/3,abs=.011)
    assert np.any(out[2]!=0) and np.any(out[5]!=0)


def test_native_periodic_domain_function_recovers_three_materials():
    box = np.array([[0.,0.,0.],[1.,1.,1.]])
    called = [0]

    def label(point):
        called[0] += 1
        q = np.array(point)
        assert np.all(q >= box[0]) and np.all(q < box[1])
        for material, center in ((3,[.96,.22,.29]),(7,[.48,.68,.70])):
            d = (q-center+.5)%1.-.5
            if d @ d < .21**2:
                return material
        return 11

    out = generate_periodic_volume_mesh(label_function=label,material_labels=[11,7,3],cell_size=.13,
                                        facet_size=.090,facet_distance=.006,seed=4)
    volumes = _measure_materials(out,box,{3,7,11})
    assert called[0] > 100 and sum(volumes.values()) == pytest.approx(1.,abs=1e-9)
    reference = 4*np.pi*.21**3/3
    assert volumes[3] == pytest.approx(reference,abs=.010)
    assert volumes[7] == pytest.approx(reference,abs=.010)
    assert set(map(tuple,out[-1])) == {(3,11),(7,11)}


def test_sampled_native_periodic_sizes_are_applied():
    scalar = _sphere(n=18)
    grid = np.indices((8,8,8),dtype=float)[0]/8
    fine_half = np.where(grid < .5,.085,.14)
    coarse = generate_periodic_volume_mesh(scalar,cell_size=.14,facet_size=.11,facet_distance=.006)
    adaptive = generate_periodic_volume_mesh(scalar,cell_size=fine_half,facet_size=fine_half*.8,
                                             facet_distance=.006)
    assert _measure(adaptive,True)[1] == pytest.approx(1.,abs=1e-10)
    assert len(adaptive[1]) > len(coarse[1])


@pytest.mark.parametrize("box", [
    [[0,0,0],[1,0,1]], [[0,0,0],[1,np.inf,1]], [[0,0,0],[1,1,1],[0,0,0]],
])
def test_invalid_rectangular_period(box):
    with pytest.raises(ValueError,match="periodic box"):
        generate_periodic_volume_mesh(_sphere(),box=box,cell_size=.1)


def test_extreme_aspect_ratio_cannot_allocate_before_vertex_budget():
    with pytest.raises(RuntimeError,match="initial periodic vertices.*budget"):
        generate_periodic_volume_mesh(_sphere(),box=[[0,0,0],[8.,.0001,1.]],
                                       cell_size=.01,max_vertices=800)


def test_bad_sampled_sizes_or_domain_labels_do_not_silently_downcast():
    with pytest.raises(ValueError,match="criteria"):
        generate_periodic_volume_mesh(_sphere(),cell_size=np.zeros((4,4,4)))
    with pytest.raises(ValueError,match="material labels"):
        generate_periodic_volume_mesh(label_function=lambda _: 4,material_labels=[3.5],cell_size=.1)
    with pytest.raises(ValueError,match="undeclared material"):
        generate_periodic_volume_mesh(label_function=lambda _: 4,material_labels=[3],cell_size=.1)



def test_periodic_mesh_true_refine_with_sampled_sizes_and_preserves_on_budget_error():
    state = PeriodicVolumeMesher(_sphere(n=20),seed=4)
    base = state.generate(cell_size=.14,facet_size=.106,facet_distance=.010)
    sample = np.indices((8,8,8),dtype=float)[0]/8
    cell = .086+.014*sample
    facet = .060+.011*sample
    with pytest.raises(RuntimeError,match="vertices|budget"):
        state.refine(cell_size=.045,facet_size=.04,facet_distance=.004,max_vertices=len(base[0])+1)
    assert all(np.array_equal(a,b) for a,b in zip(base,state.get_mesh()))

    refined = state.refine(cell_size=cell,facet_size=facet,facet_distance=.004)
    assert len(refined[1]) > len(base[1])
    assert _measure(refined,True)[1] == pytest.approx(1.,abs=1e-10)
    assert all(np.array_equal(a,b) for a,b in zip(refined,state.get_mesh()))
    # 界面附近的 dummy 顶点可能被原生投影；远离界面的原顶点必须保留，
    # 排除另一次生成恰好得到一套新网格而冒充原生细化。
    d=(base[0]-[.96,.45,.64]+.5)%1.-.5
    away=np.abs(np.linalg.norm(d,axis=1)-.245)>.10
    assert away.any()
    assert set(map(tuple,base[0][away])) <= set(map(tuple,refined[0]))


def test_periodic_optimizers_return_checked_snapshots_without_overwriting_base():
    state = PeriodicVolumeMesher(_sphere(n=20),seed=5)
    base = state.generate(cell_size=.10,facet_size=.075,facet_distance=.006)
    statuses={"bound_reached","time_limit_reached","cannot_improve","converged",
              "iteration_limit_reached","all_vertices_frozen"}
    altered_global = False
    base_vertices = set(map(tuple, base[0]))
    errors = []
    for method in ("lloyd","odt","perturb","exude"):
        try:
            optimized,status=state.optimize(method,iterations=2,time_limit=3.)
            assert status in statuses
            assert _measure(optimized,True)[1] == pytest.approx(1.,abs=1e-10)
            if method in ("lloyd","odt"):
                altered_global |= set(map(tuple,optimized[0])) != base_vertices
        except (RuntimeError, AssertionError) as exc:
            # 集中回归时保留四种优化的失败证据，而非在第一个失败处遮蔽后续。
            errors.append((method, str(exc)))
        assert all(np.array_equal(a,b) for a,b in zip(base,state.get_mesh()))
    assert not errors, errors
    assert altered_global


def test_periodic_edit_requires_a_native_base_and_rejects_malformed_options():
    state=PeriodicVolumeMesher(_sphere())
    with pytest.raises(RuntimeError,match="Generate a periodic mesh"):
        state.refine(cell_size=.1)
    with pytest.raises(RuntimeError,match="Generate a periodic mesh"):
        state.get_mesh()
    with pytest.raises(RuntimeError,match="Generate a periodic mesh"):
        state.optimize("exude")
    with pytest.raises(ValueError,match="optimizer"):
        state.optimize("unknown")
    with pytest.raises(ValueError,match="optimizer limits"):
        state.optimize("odt",iterations=0)
    with pytest.raises(ValueError,match="sliver_bound"):
        state.optimize("lloyd",sliver_bound=10.)


def test_constant_domain_does_not_enter_unbounded_native_initialization():
    with pytest.raises(ValueError,match="no resolvable material interface"):
        generate_periodic_volume_mesh(label_function=lambda _: 3,material_labels=[3],cell_size=.1)
