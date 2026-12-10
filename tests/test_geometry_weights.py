"""解析验证局部权重、面积分配及批维。"""
import numpy as np
import pytest

from compas_cgal.geometry_weights import get_local_weights, get_triangle_region_areas

STENCIL = np.array([[0,1],[1,0],[0,-1],[0,0]],dtype=float)
TRIANGLE = np.array([[2,0],[0,0],[0,2]],dtype=float)


def embed(p,dim):
    return p if dim==2 else np.c_[p,np.ones(len(p))]


@pytest.mark.parametrize("dim",[2,3])
def test_cotangent_and_batch_invariance(dim):
    a=embed(STENCIL,dim)
    batch=np.stack([a,2*a+3]).reshape(2,1,4,dim)
    output=get_local_weights(batch)
    assert output.shape==(2,1)
    np.testing.assert_allclose(output,4)


@pytest.mark.parametrize("dim",[2,3])
@pytest.mark.parametrize("method",["authalic","discrete_harmonic","mean_value","tangent","wachspress"])
def test_other_methods_are_translation_invariant(dim,method):
    a=embed(STENCIL,dim)
    score=get_local_weights(a,method=method)
    assert np.isfinite(score)
    np.testing.assert_allclose(get_local_weights(a+2,method=method),score)


@pytest.mark.parametrize("dim",[2,3])
@pytest.mark.parametrize("method,value",[("triangular",2),("barycentric",2/3),("mixed_voronoi",1),("uniform",1)])
def test_area_formula(dim,method,value):
    a=embed(TRIANGLE,dim)
    assert get_triangle_region_areas(a,method=method)==pytest.approx(value)
    assert get_triangle_region_areas(a[::-1],method=method)==pytest.approx(value)


def test_geometry_weight_invalid_inputs_and_empty_batch():
    with pytest.raises(ValueError,match="Degenerate"):
        get_local_weights(np.zeros((4,3)))
    with pytest.raises(ValueError,match="Degenerate"):
        get_triangle_region_areas(np.zeros((3,2)))
    with pytest.raises(ValueError):
        get_triangle_region_areas(np.ones((3,4)))
    assert get_local_weights(np.empty((0,4,3))).shape==(0,)
