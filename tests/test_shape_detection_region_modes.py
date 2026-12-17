"""群组模式沿用 CGAL 区域增长，标签可回索原始几何。"""
import numpy as np
import pytest

from sindre_cgal.shape_region_modes import (
    detect_mesh_planar_regions,
    detect_pointset_regions,
    detect_segmentset_lines,
    get_mesh_region_boundaries,
    get_pointset_plane_fit_statistics,
)


def planar_vertices():
    x,y = np.meshgrid(np.arange(6,dtype=float),np.arange(6,dtype=float))
    return np.column_stack((x.ravel(),y.ravel(),np.zeros(x.size)))


@pytest.mark.parametrize("sorted_seeds", [True,False])
def test_points_find_two_lines_and_restrict_seed_rows(sorted_seeds):
    x=np.linspace(-1.,1.,30)
    p=np.vstack((np.column_stack((x,np.zeros_like(x))),np.column_stack((x,np.full_like(x,5.)))))
    n=np.tile([0.,1.],(len(p),1))
    options=dict(primitive="line",max_distance=1e-8,neighbors=8,min_region_size=5,sort_seeds=sorted_seeds)
    labels,lines=detect_pointset_regions(p,n,**options)
    assert labels.dtype==np.int32 and lines.shape==(2,3)
    assert len(set(labels[:30]))==len(set(labels[30:]))==1 and labels[0]!=labels[-1]
    np.testing.assert_allclose(np.sum(lines[labels,:2]*p,axis=1)+lines[labels,2],0.,atol=1e-10)
    labels,lines=detect_pointset_regions(p,n,seed_indices=[0],**options)
    assert lines.shape==(1,3)
    assert np.all(labels[:30]==0) and np.all(labels[30:]==-1)


@pytest.mark.parametrize("sorted_seeds", [True,False])
def test_circle_radius_and_native_sort(sorted_seeds):
    theta=np.linspace(0,2*np.pi,60,endpoint=False)
    n=np.column_stack((np.cos(theta),np.sin(theta)))
    center=np.array([.4,-1.])
    p=center+2*n
    options=dict(primitive="circle",max_distance=1e-6,neighbors=12,min_region_size=10,
                 sort_seeds=sorted_seeds)
    labels,circles=detect_pointset_regions(p,n,radius_range=(1.9,2.1),**options)
    assert np.all(labels>=0) and len(circles)>0
    np.testing.assert_allclose(circles,np.tile([.4,-1.,2.],(len(circles),1)),atol=1e-6)
    labels,bad=detect_pointset_regions(p,n,radius_range=(.1,.2),**options)
    assert bad.shape==(0,3) and np.all(labels==-1)


@pytest.mark.parametrize("sorted_seeds", [True,False])
def test_sphere_fit_with_native_region_not_ransac(sorted_seeds):
    t=np.arange(100)+.5
    z=1-2*t/len(t)
    r=np.sqrt(1-z*z)
    angle=t*np.pi*(3-np.sqrt(5))
    n=np.column_stack((r*np.cos(angle),r*np.sin(angle),z))
    center=np.array([.3,-.2,.7])
    p=center+1.4*n
    labels,spheres=detect_pointset_regions(p,n,primitive="sphere",max_distance=1e-5,
        neighbors=18,min_region_size=12,sort_seeds=sorted_seeds,radius_range=(1.3,1.5))
    assert np.count_nonzero(labels>=0)>80 and len(spheres)>0
    np.testing.assert_allclose(spheres,np.tile([.3,-.2,.7,1.4],(len(spheres),1)),atol=1e-5)


@pytest.mark.parametrize("sorted_seeds", [True,False])
def test_cylinder_radius_and_axis(sorted_seeds):
    rng=np.random.default_rng(2109)
    theta=rng.uniform(0.,2*np.pi,280)
    n=np.column_stack((np.cos(theta),np.sin(theta),np.zeros_like(theta)))
    p=1.25*n+np.column_stack((np.zeros_like(theta),np.zeros_like(theta),rng.uniform(-2,2,len(theta))))
    labels,cylinders=detect_pointset_regions(p,n,primitive="cylinder",max_distance=.025,
        neighbors=18,min_region_size=15,sort_seeds=sorted_seeds,radius_range=(1.15,1.35))
    assert np.count_nonzero(labels>=0)>=15 and cylinders.shape[1]==7
    assert np.any((np.abs(cylinders[:,5])>.97)&np.isclose(cylinders[:,-1],1.25,atol=.04))
    np.testing.assert_allclose(np.linalg.norm(cylinders[:,3:6],axis=1),1.,atol=1e-12)


def test_native_plane_statistics_and_explicit_empty_seed_set():
    p=planar_vertices()
    n=np.tile([0.,0.,1.],(len(p),1))
    order,distance,deviation=get_pointset_plane_fit_statistics(p,n,neighbors=10)
    assert sorted(order)==list(range(len(p)))
    assert distance==pytest.approx(0.,abs=1e-9)
    assert deviation==pytest.approx(0.,abs=1e-6)
    ids,planes=detect_pointset_regions(p,n,primitive="plane",max_distance=1e-8,seed_indices=[])
    assert np.all(ids==-1) and planes.shape==(0,4)
    labels,planes=detect_pointset_regions(p,n,primitive="plane",max_distance=1e-8,seed_indices=[0])
    assert planes.shape==(1,4) and np.all(labels==0)
    with pytest.raises(ValueError):
        detect_pointset_regions(p,n,primitive="plane",max_distance=1e-8,seed_indices=[0,0])


def mesh_sample():
    v=np.array([[0,0,0],[1,0,0],[2,0,0],[0,1,0],[1,1,0],[2,1,0]],float)
    return v,[[0,1,4,3],[1,2,5,4]]


@pytest.mark.parametrize("fit", ["seed","least_squares"])
@pytest.mark.parametrize("sort", ["fit","area","input"])
def test_polygon_mesh_seed_fit_and_area_order(fit,sort):
    labels,planes=detect_mesh_planar_regions(mesh_sample(),max_distance=1e-9,fit=fit,sort_by=sort)
    assert labels.tolist()==[0,0] and planes.shape==(1,4)
    np.testing.assert_allclose(np.abs(planes[0]),[0,0,1,0],atol=1e-12)


def test_polygon_external_face_normals_affect_native_membership():
    labels,planes=detect_mesh_planar_regions(mesh_sample(),max_distance=1e-8,sort_by="input",
        face_normals=np.array([[0,0,2],[1,0,0]],float),max_angle=10)
    assert (len(planes)==2 and labels[0]!=labels[1]) or (len(planes)==1 and labels.tolist()==[0,-1])
    with pytest.raises(ValueError):
        detect_mesh_planar_regions(mesh_sample(),max_distance=1e-8,fit="seed",face_normals=[[0,0,1],[0,0,1]])


def test_mesh_boundary_graph_and_restricted_edge_range():
    mesh=mesh_sample()
    exterior=get_mesh_region_boundaries(mesh,[0,0])
    assert exterior.shape==(6,2) and [1,4] not in exterior.tolist()
    disjoint=get_mesh_region_boundaries(mesh,[0,1])
    assert disjoint.shape==(7,2) and [1,4] in disjoint.tolist()
    assert get_mesh_region_boundaries(mesh,[0,1],edges=[[4,1],[0,1]]).tolist()==[[0,1],[1,4]]
    assert get_mesh_region_boundaries(mesh,[0,0],edges=[[1,4]]).shape==(0,2)
    assert get_mesh_region_boundaries(mesh,[0,1],edges=[]).shape==(0,2)
    with pytest.raises(ValueError):
        get_mesh_region_boundaries(mesh,[0,1],edges=[[0,2]])


@pytest.mark.parametrize("fit", ["seed","least_squares"])
@pytest.mark.parametrize("sort", ["fit","length","input"])
def test_segment_growth_uses_original_connectivity(fit,sort):
    v=np.array([[0,0],[1,0],[3,0],[4,0],[4,0],[5,0],[7,0]],float)
    segments=np.array([[0,1],[1,2],[2,3],[4,5],[5,6]],int)
    labels,lines=detect_segmentset_lines(v,segments,max_distance=1e-8,
        min_region_size=2,sort_by=sort,fit=fit)
    assert lines.shape==(2,3)
    assert labels[0]==labels[1]==labels[2] and labels[3]==labels[4] and labels[2]!=labels[3]
    np.testing.assert_allclose(np.abs(lines),np.tile([0,1,0],(2,1)),atol=1e-12)
    with pytest.raises(ValueError):
        detect_segmentset_lines(v,[[0,1],[1,0]],max_distance=1e-8)


def test_seed_segment_uses_planar_angle_and_ignores_direction_sign():
    vertices = np.array([[0, 0], [2, 0], [3, 0], [3, 1], [2, 1]], dtype=float)
    segments = np.array([[0, 1], [2, 1], [1, 3], [1, 4]], dtype=int)
    parameters = dict(max_distance=2., fit="seed", sort_by="input", seed_indices=[0])

    labels, lines = detect_segmentset_lines(vertices, segments, max_angle=30., **parameters)
    assert labels.tolist() == [0, 0, -1, -1]
    np.testing.assert_allclose(np.abs(lines), [[0, 1, 0]], atol=1e-12)

    labels, _ = detect_segmentset_lines(vertices, segments, max_angle=50., **parameters)
    assert labels.tolist() == [0, 0, 0, -1]


def test_radius_modes_reject_degenerate_curves_and_bad_radius_order():
    p=np.column_stack((np.arange(15),np.zeros(15)))
    n=np.tile([0.,1.],(len(p),1))
    labels,circles=detect_pointset_regions(p,n,primitive="circle",max_distance=.01,
        radius_range=(.1,2.),sort_seeds=False,min_region_size=6)
    assert np.all(labels==-1) and circles.shape==(0,3)
    with pytest.raises(ValueError):
        detect_pointset_regions(p,n,primitive="circle",max_distance=.01,radius_range=(2.,.1))
