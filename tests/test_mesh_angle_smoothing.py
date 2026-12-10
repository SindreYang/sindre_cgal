"""CGAL 保拓扑角度平滑的解析面片及约束回归。"""

import numpy as np
import pytest

from compas_cgal.mesh_angle_smoothing import smooth_mesh_angles


def fan():
    v=np.asarray([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[.91,.07,0]],dtype=float)
    f=np.asarray([[0,1,4],[1,2,4],[2,3,4],[3,0,4]])
    return v,f


def grid():
    m,n=6,6
    x,y=np.meshgrid(np.arange(m)/4.,np.arange(n)/4.,indexing="ij")
    v=np.column_stack((x.ravel(),y.ravel(),np.zeros(m*n)))
    v[7,:2]+=[.09375,.015625]
    v[14,:2]+=[-.0625,.078125]
    v[21,:2]+=[.09375,-.0625]
    v[28,:2]+=[-.0625,-.078125]
    v[:,2]=.25*v[:,0]+.5*v[:,1]+3.
    a=np.arange(m*n).reshape(m,n)[:-1,:-1].ravel()
    return v,np.vstack((np.column_stack((a,a+n,a+n+1)),np.column_stack((a,a+n+1,a+1))))


def minimum_angle(v,f):
    a,b,c=v[f].transpose(1,0,2)
    def dot(u, v):
        return np.einsum("ij,ij->i",u,v)
    areas=np.linalg.norm(np.cross(b-a,c-a),axis=1)
    return np.min(np.hstack([np.arctan2(areas,dot(u,v))
                              for u,v in [(b-a,c-a),(a-b,c-b),(a-c,b-c)]]))


@pytest.mark.parametrize("project", [True,False])
def test_planar_fan_improves_min_angle_and_preserves_boundary(project):
    v,f=fan()
    source_v,source_f=v.copy(),f.copy()
    result,faces=smooth_mesh_angles((v,f),iterations=20,project=project)
    np.testing.assert_array_equal(faces,f)
    np.testing.assert_array_equal(result[:4],v[:4])
    np.testing.assert_allclose(result[:,2],0,atol=1e-14)
    assert np.linalg.norm(result[-1]-v[-1])>.05
    assert minimum_angle(result,faces) > minimum_angle(v,f)+.05
    np.testing.assert_array_equal(v,source_v)
    np.testing.assert_array_equal(f,source_f)


def test_valid_edge_and_explicit_vertex_are_pinned_on_oblique_patch():
    v,f=grid()
    fixed=[7,8,14]
    border=np.flatnonzero((v[:,0]==0)|(v[:,0]==1.25)|(v[:,1]==0)|(v[:,1]==1.25))
    result,faces=smooth_mesh_angles(
        (v,f),fixed_vertices=[14],constrained_edges=[[8,7]],iterations=8,
    )
    np.testing.assert_array_equal(result[fixed],v[fixed])
    np.testing.assert_array_equal(result[border],v[border])
    np.testing.assert_array_equal(faces,f)
    np.testing.assert_allclose(result[:,2],.25*result[:,0]+.5*result[:,1]+3.,atol=1e-13)
    assert minimum_angle(result,faces)+1e-10>=minimum_angle(v,f)
    assert not np.array_equal(result,v)


def test_every_vertex_pinned_can_stay_exactly_unchanged():
    v,f=fan()
    v=(v+1/3)*1e150
    actual,faces=smooth_mesh_angles((v,f),fixed_vertices=np.arange(len(v)))
    np.testing.assert_array_equal(actual,v)
    np.testing.assert_array_equal(faces,f)


@pytest.mark.parametrize("case", [
    "iterations","project","edge_missing","edge_equal","edge_outside","edge_float",
    "fixed_bool","fixed_outside","bad_face","empty","isolated","non_manifold","self_intersect",
])
def test_invalid_meshes_and_constraint_arguments(case):
    v,f=fan()
    options={}
    if case=="iterations":
        options["iterations"]=0
    elif case=="project":
        options["project"]=2
    elif case=="edge_missing":
        options["constrained_edges"]=[[0,2]]
    elif case=="edge_equal":
        options["constrained_edges"]=[[0,0]]
    elif case=="edge_outside":
        options["constrained_edges"]=[[0,5]]
    elif case=="edge_float":
        options["constrained_edges"]=[[0.,4.]]
    elif case=="fixed_bool":
        options["fixed_vertices"]=[True]
    elif case=="fixed_outside":
        options["fixed_vertices"]=np.array([2**63],dtype=np.uint64)
    elif case=="bad_face":
        f[0,0]=f[0,1]
    elif case=="empty":
        f=f[:0]
    elif case=="isolated":
        v=np.vstack((v,[2,2,0]))
    elif case=="non_manifold":
        v=np.array([[0,0,0],[1,0,0],[0,1,0],[-1,0,0],[0,-1,0]])
        f=np.array([[0,1,2],[0,3,4]])
    elif case=="self_intersect":
        v=np.array([[0,0,0],[2,0,0],[0,2,0],[.2,.2,-1],[.9,.2,1],[.2,.9,1]])
        f=np.array([[0,1,2],[3,4,5]])
    with pytest.raises((TypeError,ValueError)):
        smooth_mesh_angles((v,f),**options)
