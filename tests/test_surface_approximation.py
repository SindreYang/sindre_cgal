"""CGAL VSA 面代理、近似网格和失败状态的解析回归。"""

import numpy as np
import pytest

from sindre_cgal.surface_approximation import approximate_surface_vsa


def grid():
    x, y = np.meshgrid(np.linspace(0, 1, 13), np.linspace(0, 1, 12))
    vertices = np.column_stack((x.ravel(), y.ravel(), np.zeros(x.size) + 2))
    faces = []
    for iy in range(11):
        for ix in range(12):
            a = iy*13 + ix
            faces.extend(([a, a+1, a+14], [a, a+14, a+13]))
    return vertices, np.asarray(faces)


def cube(resolution=4):
    ids, faces, group = {}, [], []
    for axis in range(3):
        a, b = (axis+1) % 3, (axis+2) % 3
        for side in (-1, 1):
            for i in range(resolution):
                for j in range(resolution):
                    corners = []
                    for sa, sb in [(0,0),(1,0),(1,1),(0,1)]:
                        pt = [0, 0, 0]
                        pt[axis], pt[a], pt[b] = (resolution if side > 0 else 0), i+sa, j+sb
                        pt = tuple(pt)
                        corners.append(ids.setdefault(pt, len(ids)))
                    t = [[corners[0], corners[1], corners[2]], [corners[0], corners[2], corners[3]]]
                    faces.extend(t if side > 0 else [tri[::-1] for tri in t])
                    group.extend([2*axis+(side > 0)]*2)
    return (np.asarray(list(ids), dtype=float)/resolution, np.asarray(faces)), np.asarray(group)


def area(v, f):
    a, b, c = v[f].transpose(1, 0, 2)
    return np.linalg.norm(np.cross(b-a, c-a), axis=1).sum()/2


def volume(v, f):
    a, b, c = v[f].transpose(1,0,2)
    return np.einsum("ij,ij->i", a, np.cross(b,c)).sum()/6


def assert_closed(f):
    e = np.vstack((f[:, [0,1]], f[:, [1,2]], f[:, [2,0]]))
    _, counts = np.unique(np.sort(e, axis=1), axis=0, return_counts=True)
    np.testing.assert_array_equal(counts, 2)


def test_planar_grid_partition_only():
    mesh = grid()
    result = approximate_surface_vsa(mesh,max_proxies=1)
    assert result.face_labels.dtype == np.int32
    np.testing.assert_array_equal(result.face_labels, 0)
    np.testing.assert_allclose(result.proxy_normals, [[0,0,1]], atol=1e-12)
    assert result.mesh is None
    assert result.reconstruction_status == "not_requested"


def test_planar_grid_reconstructs_open_area():
    v0,f0=grid()
    original=(v0.copy(),f0.copy())
    result=approximate_surface_vsa(
        (v0,f0),max_proxies=1,reconstruct=True,subdivision_ratio=.05,optimize_anchors=False,
    )
    assert result.reconstruction_status == "ready"
    v,f=result.mesh
    assert len(f)<len(f0)
    np.testing.assert_allclose(v[:,2],2,atol=1e-12)
    assert area(v,f)==pytest.approx(1.,abs=1e-10)
    assert np.all(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]])[:,2]>0)
    np.testing.assert_array_equal(v0,original[0])
    np.testing.assert_array_equal(f0,original[1])


@pytest.mark.parametrize("seeding", ["hierarchical", "incremental"])
def test_cube_six_face_proxies_preserve_original_face_rows(seeding):
    (v,f), group = cube()
    order=np.random.default_rng(73).permutation(len(f))
    result=approximate_surface_vsa((v,f[order]),max_proxies=6,seeding=seeding)
    assert result.proxy_normals.shape==(6,3)
    restored=result.face_labels[np.argsort(order)]
    # 层次法可陷入合法局部最优；反排回原面后，用解析面积加权法向复查每个代理。
    axes = np.repeat(np.eye(3), 2, axis=0)
    axes[::2] *= -1
    for proxy, normal in enumerate(result.proxy_normals):
        expected = axes[group[restored==proxy]].sum(axis=0)
        np.testing.assert_allclose(normal, expected/np.linalg.norm(expected), atol=1e-10)
    if seeding == "incremental":
        assert all(np.unique(restored[group==plane]).size==1 for plane in range(6))
        assert len(set(restored))==6


def test_cube_reconstruction_closure_and_volume():
    mesh,_=cube()
    result=approximate_surface_vsa(
        mesh,max_proxies=6,seeding="incremental",reconstruct=True,subdivision_ratio=.07,
        optimize_anchors=False,
    )
    assert result.reconstruction_status=="ready"
    v,f=result.mesh
    assert_closed(f)
    assert volume(v,f)==pytest.approx(1.,abs=1e-10)
    assert len(f)<len(mesh[1])


def test_cgal_reconstruction_result_cannot_bypass_mesh_validity():
    mesh,_=cube()
    result=approximate_surface_vsa(
        mesh,max_proxies=12,seeding="incremental",reconstruct=True,
        subdivision_ratio=.07,optimize_anchors=False,
    )
    # 优先队列的等值选择可能随平台改变。若 CGAL 否决拓扑，不能返回面汤作为网格。
    if result.reconstruction_status=="ready":
        assert_closed(result.mesh[1])
        assert volume(*result.mesh)>0
    else:
        assert result.reconstruction_status in {"cgal_non_manifold","invalid_output","different_topology"}
        assert result.mesh is None
    assert (result.face_labels>=0).all()


def test_closed_single_proxy_is_not_a_reconstructed_mesh():
    mesh,_=cube()
    result=approximate_surface_vsa(mesh,max_proxies=1,reconstruct=True)
    np.testing.assert_array_equal(result.face_labels,0)
    assert result.mesh is None and result.reconstruction_status=="degenerate_proxies"


@pytest.mark.parametrize("case", [
    "zero_budget","too_many","seeding","iterations","ratio","drop",
    "empty","inward","unattached","disconnected","invalid_index","bad_vertices","degenerate",
])
def test_invalid_inputs(case):
    (v,f),_=cube()
    args={"max_proxies":6}
    if case == "zero_budget":
        args["max_proxies"]=0
    elif case == "too_many":
        args["max_proxies"]=len(f)
    elif case == "seeding":
        args["seeding"]="random"
    elif case == "iterations":
        args["iterations"]=0
    elif case == "ratio":
        args["subdivision_ratio"]=float("nan")
    elif case == "drop":
        args["min_error_drop"]=1.
    elif case == "empty":
        f=f[:0]
    elif case == "inward":
        f=f[:,::-1]
    elif case == "unattached":
        v=np.vstack((v,[2.,2.,2.]))
    elif case == "disconnected":
        v,f=np.vstack((v,v+3)),np.vstack((f,f+len(v)))
    elif case == "invalid_index":
        f[0,0]=len(v)
    elif case == "bad_vertices":
        v[0,0]=float("inf")
    elif case == "degenerate":
        f[0,0]=f[0,1]
    with pytest.raises(ValueError):
        approximate_surface_vsa((v,f),**args)


def test_vsa_l2_plane_proxies_on_nonplanar_mesh():
    mesh, _ = cube()
    result = approximate_surface_vsa(mesh, max_proxies=6, seeding="incremental", error_metric="l2")
    assert result.face_labels.shape == (len(mesh[1]),)
    assert result.face_labels.dtype == np.int32
    np.testing.assert_array_equal(np.unique(result.face_labels), np.arange(len(result.proxy_normals)))
    assert np.isfinite(result.proxy_normals).all()
    np.testing.assert_allclose(np.linalg.norm(result.proxy_normals, axis=1), 1.)
    assert result.mesh is None and result.reconstruction_status == "not_requested"


def test_vsa_metric_defaults_and_plane_normal():
    mesh = grid()
    default = approximate_surface_vsa(mesh, max_proxies=1)
    l21 = approximate_surface_vsa(mesh, max_proxies=1, error_metric="l21")
    l2 = approximate_surface_vsa(mesh, max_proxies=1, error_metric="l2", reconstruct=True,
                                subdivision_ratio=.05, optimize_anchors=False)
    np.testing.assert_array_equal(default.face_labels, l21.face_labels)
    np.testing.assert_array_equal(default.proxy_normals, l21.proxy_normals)
    np.testing.assert_array_equal(l2.face_labels, 0)
    np.testing.assert_allclose(np.abs(l2.proxy_normals), [[0, 0, 1]], atol=1e-12)
    assert l2.reconstruction_status == "ready"
    assert area(*l2.mesh) == pytest.approx(1., abs=1e-10)
    with pytest.raises(ValueError, match="error_metric"):
        approximate_surface_vsa(mesh, max_proxies=1, error_metric="unknown")
