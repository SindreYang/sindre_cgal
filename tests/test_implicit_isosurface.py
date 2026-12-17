"""连续等值面回调和 Dual Contouring 原生拓扑选项。"""
import numpy as np
import pytest

from sindre_cgal.isosurfacing import get_grid_isosurface, get_implicit_isosurface


def test_continuous_bisection_queries_inside_edges_not_only_samples():
    args = ([[.2, -.5, -.5], [1.1, .5, .5]], (6,7,8))
    x0=np.sqrt(.6)
    seen=set()

    def value(x,y,z):
        seen.add(x)
        return x*x-.6

    linear,_=get_implicit_isosurface(value,*args,method="marching_cubes",edge_intersection="linear")
    samples=len(seen)
    seen.clear()
    refined,f=get_implicit_isosurface(value,*args,method="marching_cubes",edge_intersection="bisection")
    assert len(f)>0 and len(seen)>samples
    assert np.max(np.abs(refined[:,0]-x0))<1e-6
    assert np.max(np.abs(linear[:,0]-x0))>1e-4


@pytest.mark.parametrize("provided_gradient", [False,True])
def test_continuous_dual_contour_analytic_and_finite_differences(provided_gradient):
    calls=[0]

    def value(x,y,z):
        return (x-.11)**2+(y+.07)**2+(z-.04)**2-.43**2

    def gradient(x,y,z):
        calls[0]+=1
        return (2*(x-.11),2*(y+.07),2*(z-.04))

    opts={"gradient":gradient} if provided_gradient else {"difference_step":.001}
    p,f=get_implicit_isosurface(value,[[-.8]*3,[.8]*3],(12,13,14),method="dual_contouring",**opts)
    assert p.shape[1]==3 and len(p)>60 and f.shape[1]==3
    assert np.max(np.abs(np.linalg.norm(p-[.11,-.07,.04],axis=1)-.43))<.05
    assert (calls[0]>0)==provided_gradient


def test_native_dual_triangulation_inserts_edge_crossing_vertices():
    origin=np.array([-.83,-.79,-.88])
    spacing=np.array([.142,.157,.134])
    grid=origin[:,None,None,None]+spacing[:,None,None,None]*np.indices((13,12,15))
    center=np.array([.081,-.017,.051])
    values=np.sum((grid-center[:,None,None,None])**2,axis=0)-.418**2
    p,dia=get_grid_isosurface(values,origin=origin,spacing=spacing,method="dual_contouring")
    q,native=get_grid_isosurface(values,origin=origin,spacing=spacing,method="dual_contouring",triangulation="native")
    assert native.shape[1]==3 and dia.shape[1]==3 and len(q)>len(p)
    assert len(native)>len(dia)
    assert np.max(native)<len(q)


@pytest.mark.parametrize("method", ["implicit","grid"])
def test_dual_constraint_is_optional_without_changing_face_width(method):
    if method=="implicit":
        p,f=get_implicit_isosurface(lambda x,y,z: x-.37, [[0,0,0],[1,1,1]],(7,7,7),
            method="dual_contouring",quads=True,constrain_to_cell=False)
        x=.37
    else:
        values=np.indices((6,7,8))[0]-2.3
        p,f=get_grid_isosurface(values,method="dual_contouring",quads=True,constrain_to_cell=False)
        x=2.3
    assert len(f) and f.shape[1]==4
    np.testing.assert_allclose(p[:,0],x,atol=2e-3)


@pytest.mark.parametrize("kw", [
    {"gradient":lambda x,y,z:[1,0,0]}, {"difference_step":.01}, {"quads":True},
])
def test_cubes_reject_features_that_would_be_ignored(kw):
    with pytest.raises(ValueError):
        get_implicit_isosurface(lambda x,y,z:x-.4,[[0,0,0],[1,1,1]],(4,4,4),**kw)


def test_callback_failures_are_exceptions_not_partial_surfaces():
    with pytest.raises(ValueError):
        get_implicit_isosurface(lambda x,y,z:float("nan"),[[0,0,0],[1,1,1]],(4,4,4))
    with pytest.raises(OverflowError):
        get_implicit_isosurface(lambda x,y,z:x-.4,[[0,0,0],[1,1,1]],(4,4,4),callback_limit=1)


# 15ebe0f 验收保留的原始试片，仅将 shape= 适配为 resolution=。
@pytest.mark.parametrize("method", ["marching_cubes", "topological_marching_cubes"])
def test_implicit_edge_bisection_evaluates_inside_each_crossing_segment(method):
    calls=[]
    def potential(x,y,z):
        calls.append(x)
        return x**3
    opts=dict(bounds=((0.,-1.,-1.),(1.,1.,1.)),resolution=(6,5,5),level=.045,method=method)
    linear,_=get_implicit_isosurface(potential,edge_intersection="linear",**opts)
    sampled=set(calls)
    calls.clear()
    direct,faces=get_implicit_isosurface(potential,edge_intersection="bisection",**opts)
    target=.045**(1./3.)
    assert len(direct) and faces.shape[1]==3
    assert np.max(np.abs(direct[:,0]-target))<3e-4
    assert np.min(np.abs(linear[:,0]-target))>.01
    assert set(calls)-sampled  # Not merely evaluating a prefilled sample grid.


def test_marching_cubes_bisection_propagates_mid_edge_callback_failure():
    def field(x, y, z):
        if abs(x - .3) < 1e-14:
            raise RuntimeError("edge probe")
        return x ** 3

    with pytest.raises(RuntimeError, match="edge probe"):
        get_implicit_isosurface(
            field, bounds=((0., -1., -1.), (1., 1., 1.)), resolution=(6, 5, 5), level=.045,
            method="marching_cubes", edge_intersection="bisection",
        )


@pytest.mark.parametrize("method", ["marching_cubes", "topological_marching_cubes"])
def test_marching_cubes_bisection_preserves_native_nudging_at_equal_grid_value(method):
    def potential(x, y, z):
        return x - .4

    args = (potential, [[0., 0., 0.], [1., 1., 1.]], (6, 5, 5))
    linear, linear_faces = get_implicit_isosurface(*args, method=method, edge_intersection="linear")
    refined, refined_faces = get_implicit_isosurface(*args, method=method, edge_intersection="bisection")
    assert len(linear_faces) and len(refined_faces) == len(linear_faces)
    np.testing.assert_allclose(linear[:, 0], .4, rtol=0., atol=1e-7)
    np.testing.assert_array_equal(refined, linear)
    np.testing.assert_array_equal(refined_faces, linear_faces)
