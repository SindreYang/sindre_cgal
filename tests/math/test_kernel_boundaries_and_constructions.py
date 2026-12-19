"""核模式区分带绕向的结果、构造对象和边界。"""
from fractions import Fraction

import numpy as np
import pytest

from sindre_cgal.geometry_primitives import get_oriented_circumball_side, get_rational_rotation_2
from sindre_cgal.kernel_d_predicates import (
    affine_transform_points, compare_lexicographic_points, do_intersect_linear_objects,
    get_linear_object_intersection, get_oriented_circumsphere_side, get_hyperplane_side,
    get_sphere_center, get_squared_distances,
)


@pytest.mark.parametrize("dim", [2,3,5,8])
def test_oriented_sphere_negates_with_reversed_simplex(dim):
    d=np.vstack((np.zeros(dim),np.eye(dim)))
    queries=np.vstack((np.full(dim,.125),d[0],np.full(dim,2.)))
    fn=get_oriented_circumball_side if dim in (2,3) else get_oriented_circumsphere_side
    forward=fn(d,queries)
    reverse=fn(d[[1,0,*range(2,len(d))]],queries)
    assert forward[1]==0 and forward[0]!=0 and forward[0]==-forward[2]
    np.testing.assert_array_equal(forward,-reverse)


def test_center_sides_affine_and_values_use_all_coordinates():
    n=5
    a=np.vstack((np.zeros(n),np.eye(n)))
    np.testing.assert_allclose(get_sphere_center(a),.5)
    b=a.copy()
    b[:,-1]+=.5
    np.testing.assert_allclose(get_squared_distances(a,b),.25)
    np.testing.assert_array_equal(compare_lexicographic_points(a,b),-1)
    coeff=[0.,0.,0.,0.,1.,-.5]
    np.testing.assert_array_equal(get_hyperplane_side(coeff,b),[0,0,0,0,0,1])
    m=np.eye(n+1)
    m[0,-1]=2.
    actual=affine_transform_points(a,m)
    np.testing.assert_allclose(actual,a+[2.,0.,0.,0.,0.])
    with pytest.raises(ValueError,match="independent"):
        get_sphere_center(a[[0,1,2,3,4,0]])


def test_exact_linear_intersection_type_and_unsatisfied_ray():
    plane=("hyperplane",[0.,1.,0.,0.])
    line=("line",[[1.,-1.,0.],[1.,1.,0.]])
    assert do_intersect_linear_objects(plane,line)
    kind,p=get_linear_object_intersection(line,plane)
    assert kind=="point"
    np.testing.assert_array_equal(p,[[1.,0.,0.]])
    ray=("ray",[[1.,1.,0.],[1.,2.,0.]])
    assert not do_intersect_linear_objects(ray,plane)
    assert get_linear_object_intersection(ray,plane) is None
    a=("segment",[[0.,0.,0.],[2.,0.,0.]])
    b=("segment",[[1.,0.,0.],[3.,0.,0.]])
    kind,s=get_linear_object_intersection(a,b)
    assert kind=="segment"
    np.testing.assert_array_equal(np.sort(s[:,0]),[1.,2.])


def test_native_rational_rotation_exact_matrix():
    matrix,coefficients=get_rational_rotation_2((2.,3.),epsilon=1e-8,exact=True)
    x,y,u,v=map(Fraction,coefficients)
    assert x==v and y==-u and x*x+u*u==1
    np.testing.assert_allclose(matrix[:,0],np.array([2.,3.])/np.sqrt(13),atol=2e-8,rtol=0.)
