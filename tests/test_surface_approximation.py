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
        args["seeding"]="not_a_method"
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



def test_native_vsa_random_seed_runs_in_single_task_subprocess():
    (v, f), _ = cube(3)
    args = dict(max_proxies=5, iterations=3, seeding="random", random_seed=721,
                seed_relaxations=1, return_details=True)
    before_v, before_f = v.copy(), f.copy()
    first = approximate_surface_vsa((v, f), **args)
    second = approximate_surface_vsa((v, f), **args)
    np.testing.assert_array_equal(first.approximation.face_labels, second.approximation.face_labels)
    np.testing.assert_array_equal(first.approximation.proxy_normals, second.approximation.proxy_normals)
    assert first.fit_error == second.fit_error
    assert first.approximation.face_labels.shape == (len(f),)
    assert len(first.approximation.proxy_normals) == 5
    assert first.approximation.reconstruction_status == "not_requested"
    np.testing.assert_array_equal(v, before_v)
    np.testing.assert_array_equal(f, before_f)


def test_native_vsa_refuses_random_rng_in_parent_and_reused_worker():
    from sindre_cgal import _surface_approximation
    from sindre_cgal.isolation import IsolatedAlgorithmPool
    from sindre_cgal.isolation import RemoteAlgorithmError

    (v, f), _ = cube(2)
    arguments = (
        v, f.astype(np.int32), 3, 1, 0., 2, False, 5., True, 0,
        np.empty((0, 4), dtype=np.int32), 1, False, 0., 1,
        5., False, False, True, False, False, 42,
    )
    with pytest.raises(RuntimeError, match="fresh single-task worker"):
        _surface_approximation.run_options(*arguments)
    with IsolatedAlgorithmPool(1) as pool:
        pid = pool.run("os:getpid")
        with pytest.raises(RemoteAlgorithmError, match="fresh single-task worker"):
            pool.run("sindre_cgal._surface_approximation:run_options", *arguments)
        assert pool.run("os:getpid") == pid


@pytest.mark.parametrize("seed", [-1, 2**32, 0.25, True])
def test_random_vsa_seed_validates_before_creating_child(seed):
    mesh, _ = cube(2)
    outcome = TypeError if isinstance(seed, (float, bool)) else ValueError
    with pytest.raises(outcome, match="random_seed|integer"):
        approximate_surface_vsa(mesh, max_proxies=3, seeding="random", random_seed=seed)
    with pytest.raises(ValueError, match="requires VSA random"):
        approximate_surface_vsa(mesh, max_proxies=3, random_seed=0)


def test_explicit_seed_relaxation_and_unchanged_default_dispatch():
    from sindre_cgal import _surface_approximation

    (v, f), _ = cube(3)
    f = f.astype(np.int32)
    legacy = _surface_approximation.run(v, f, 4, 20, 0., 0, False, 5., True, 0)
    result = approximate_surface_vsa((v, f), max_proxies=4)
    np.testing.assert_array_equal(result.face_labels, legacy[0])
    np.testing.assert_array_equal(result.proxy_normals, legacy[1])
    rel = approximate_surface_vsa((v, f), max_proxies=4, seed_relaxations=1)
    assert rel.face_labels.shape == (len(f),)
    assert set(rel.face_labels) == set(range(len(rel.proxy_normals)))


def test_vsa_edits_use_active_proxies_and_keep_original_face_rows():
    mesh = grid()
    edits = [("add", 1, 2), ("best_merge", False), ("merge", 0, 1), ("split", 0, 2, 3)]
    result = approximate_surface_vsa(mesh, max_proxies=1, edits=edits, return_details=True)
    np.testing.assert_array_equal(result.edit_log[:, :3], [[0, 1, 2], [5, 2, 2], [1, 2, 1], [2, 1, 2]])
    np.testing.assert_array_equal(result.edit_log[1, -2:], [0, 1])
    np.testing.assert_array_equal(result.edit_log[[0, 3], 5], [1, 1])
    assert result.approximation.face_labels.shape == (len(mesh[1]),)
    assert set(result.approximation.face_labels) == {0, 1}
    assert result.fit_error == pytest.approx(0., abs=1e-10)


def test_vsa_diffusion_degeneracy_branch_still_counts_faces():
    mesh = grid()
    result = approximate_surface_vsa(mesh, max_proxies=1, edits=[("diffuse", 2, 3)], return_details=True)
    np.testing.assert_array_equal(result.edit_log[:, :3], [[4, 1, 3]])
    assert result.edit_log[0, 5] == 2 and set(result.approximation.face_labels) == {0, 1, 2}


def test_vsa_native_teleport_moves_coplanar_seeds_to_a_curved_component():
    v, f = grid()
    warped = v.copy()
    warped[:, 2] += (warped[:, 0] - 0.5)**2
    mesh = np.vstack((warped, v + [3, 0, 0])), np.vstack((f, f + len(v)))
    result = approximate_surface_vsa(mesh, max_proxies=2, allow_disconnected=True,
                                    edits=[("split", 1, 2, 3), ("teleport", 1, 2, True)], return_details=True)
    np.testing.assert_array_equal(result.edit_log[:, :3], [[2, 2, 3], [3, 3, 3]])
    assert result.edit_log[1, 5] == 1
    first, second = np.split(result.approximation.face_labels, 2)
    assert len(np.unique(first)) == 2 and len(np.unique(second)) == 1
    assert set(first).isdisjoint(second)


def test_vsa_convergence_and_actual_original_coordinate_proxy_planes():
    mesh = grid()
    result = approximate_surface_vsa(mesh, max_proxies=1, error_metric="l2", iterations=12,
                                    convergence_threshold=.01, convergence_interval=3, return_details=True)
    assert result.converged is True
    assert result.fit_error == pytest.approx(0., abs=1e-16)
    assert result.proxy_planes.shape == (1, 4)
    normal, distance = result.proxy_planes[0, :3], result.proxy_planes[0, 3]
    assert np.linalg.norm(normal) == pytest.approx(1.)
    np.testing.assert_allclose(mesh[0] @ normal + distance, 0., atol=2e-12)
    assert result.approximation.mesh is None
    with pytest.raises(ValueError, match="interval"):
        approximate_surface_vsa(mesh, max_proxies=1, iterations=5, convergence_threshold=.01, convergence_interval=3)


def test_vsa_multiple_components_initialization_and_cross_merge_rejection():
    v, f = grid()
    mesh = np.vstack((v, v + [0, 0, 2.])), np.vstack((f, f+len(v)))
    with pytest.raises(ValueError, match="face-connected"):
        approximate_surface_vsa(mesh, max_proxies=2)
    with pytest.raises(ValueError, match="budget"):
        approximate_surface_vsa(mesh, max_proxies=1, allow_disconnected=True)
    with pytest.raises(ValueError, match="adjacent proxy"):
        approximate_surface_vsa(mesh, max_proxies=2, allow_disconnected=True, edits=[("merge", 0, 1)])
    result = approximate_surface_vsa(mesh, max_proxies=2, allow_disconnected=True)
    first, second = np.split(result.face_labels, 2)
    assert len(np.unique(first)) == len(np.unique(second)) == 1
    assert first[0] != second[0]


def _curved_outline_disk():
    angle = np.arange(36) * (2 * np.pi / 36)
    radius = 1. + np.cos(3 * angle) * .08
    circ = np.column_stack((radius*np.cos(angle), radius*np.sin(angle), np.zeros_like(angle)))
    v = np.vstack((circ, np.zeros(3)))
    f = np.array([[i, (i+1)%36, 36] for i in range(36)])
    return v, f


@pytest.mark.parametrize("setup", [
    {"boundary_subdivision_ratio": .055, "relative_to_chord": True},
    {"boundary_subdivision_ratio": .055, "with_dihedral_angle": True, "optimize_boundary_anchors": False, "pca_plane": True},
    {"boundary_subdivision_ratio": .03, "optimize_anchors": False},
])
def test_vsa_independent_boundary_modes_do_not_change_original_face_labels(setup):
    mesh = _curved_outline_disk()
    fine = approximate_surface_vsa(mesh, max_proxies=1, reconstruct=True, subdivision_ratio=.08, **setup)
    np.testing.assert_array_equal(fine.face_labels, np.zeros(len(mesh[1])))
    assert fine.reconstruction_status == "ready"
    assert area(*fine.mesh) > 0


@pytest.mark.parametrize("kwargs,pattern", [
    ({"optimize_anchors": False, "optimize_boundary_anchors": True}, "anchor optimization"),
    ({"boundary_subdivision_ratio": np.nan}, "tolerance"),
    ({"seed_relaxations": 0}, "relaxation"),
    ({"edits": [("add", 0, 2)]}, "add count"),
    ({"edits": [("split", 0, 1, 2)]}, "split proxy"),
    ({"edits": [("best_merge", 7)]}, "flag"),
])
def test_vsa_explicit_modes_reject_bad_arguments(kwargs, pattern):
    with pytest.raises((ValueError, TypeError), match=pattern):
        approximate_surface_vsa(grid(), max_proxies=1, **kwargs)
