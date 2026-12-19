import numpy as np
import pytest
from sindre_cgal.skeletonization import (
    SkeletonizationSolver,
    get_mesh_skeleton_graph,
    mesh_skeleton,
    mesh_skeleton_with_mapping,
)


def test_mesh_skeleton():
    """Test mesh skeletonization with a simple box."""
    # Create test box mesh
    mesh = _box()

    # Get skeleton
    edges = mesh_skeleton(mesh)

    # Basic validation
    assert isinstance(edges, list)
    assert len(edges) > 0
    assert isinstance(edges[0], tuple)
    assert len(edges[0]) == 2
    assert len(edges[0][0]) == 3  # 3D points


def test_mesh_skeleton_with_mapping():
    """Test mesh skeletonization with vertex mapping."""
    # Create test box mesh
    mesh = _box()
    vertices, faces = mesh

    # Get skeleton with mapping
    edges, vertex_indices = mesh_skeleton_with_mapping(mesh)

    # Basic validation of edges
    assert isinstance(edges, list)
    assert len(edges) > 0
    assert isinstance(edges[0], tuple)
    assert len(edges[0]) == 2
    assert len(edges[0][0]) == 3  # 3D points

    # Validate vertex indices
    assert isinstance(vertex_indices, list)
    assert len(vertex_indices) == len(edges)

    # Each edge should have vertex indices for start and end
    for indices in vertex_indices:
        assert isinstance(indices, tuple)
        assert len(indices) == 2
        start_indices, end_indices = indices

        # Each skeleton vertex maps to one or more original vertices
        assert isinstance(start_indices, list)
        assert isinstance(end_indices, list)

        # Indices should be valid
        num_vertices = len(vertices)
        for idx in start_indices:
            assert 0 <= idx < num_vertices
        for idx in end_indices:
            assert 0 <= idx < num_vertices


def _box():
    v = np.array([[0., 0., 0.], [4., 0., 0.], [4., 1., 0.], [0., 1., 0.],
                  [0., 0., 1.], [4., 0., 1.], [4., 1., 1.], [0., 1., 1.]])
    f = np.array([[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7],
                  [0, 1, 5], [0, 5, 4], [1, 2, 6], [1, 6, 5],
                  [2, 3, 7], [2, 7, 6], [3, 0, 4], [3, 4, 7]])
    return v, f


def test_skeleton_graph_connectivity_and_complete_source_partition():
    v, f = _box()
    nodes, edges, groups = get_mesh_skeleton_graph((v, f))
    assert nodes.ndim == 2 and nodes.shape[1] == 3 and np.isfinite(nodes).all()
    assert edges.shape[1] == 2 and np.all((edges >= 0) & (edges < len(nodes)))
    assert len(groups) == len(nodes)
    np.testing.assert_array_equal(np.sort(np.concatenate(groups)), np.arange(len(v)))


def test_skeleton_graph_rejects_open_surface_before_solving():
    v, f = _box()
    with pytest.raises(ValueError, match="closed"):
        get_mesh_skeleton_graph((v, f[1:]))


def test_skeleton_graph_rejects_disconnected_closed_shells():
    v, f = _box()
    with pytest.raises(ValueError, match="one connected component"):
        get_mesh_skeleton_graph((np.vstack([v, v + 10]), np.vstack([f, f + len(v)])))


def test_skeleton_graph_rejects_pinched_manifold():
    v = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1],
                  [-1, 0, 0], [0, -1, 0], [0, 0, -1]])
    f1 = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    f2 = np.array([0, 4, 5, 6])[f1][:, ::-1]
    with pytest.raises(ValueError, match="manifold|topology|valid triangle"):
        get_mesh_skeleton_graph((v, np.vstack([f1, f2])))


@pytest.mark.parametrize("bad_index", [2**32, -1, 2.5])
def test_legacy_skeleton_rejects_lossy_indices(bad_index):
    v, f = _box()
    f = f.astype(np.float64 if isinstance(bad_index, float) else np.int64)
    f[0, 0] = bad_index
    with pytest.raises(ValueError, match="index|indices"):
        mesh_skeleton((v, f))


def test_skeleton_graph_rejects_empty_mesh_and_isolated_input():
    with pytest.raises(ValueError, match="nonempty closed"):
        get_mesh_skeleton_graph((np.empty((0, 3)), np.empty((0, 3), dtype=np.int32)))
    v, f = _box()
    with pytest.raises(ValueError, match="isolated"):
        get_mesh_skeleton_graph((np.vstack([v, [11., 12., 13.]]), f))


def test_skeleton_graph_default_convergence_parameters_preserve_output():
    mesh = _box()
    implicit = get_mesh_skeleton_graph(mesh)
    explicit = get_mesh_skeleton_graph(mesh, max_iterations=500, area_variation_factor=0.0001)
    np.testing.assert_allclose(implicit[0], explicit[0])
    np.testing.assert_array_equal(implicit[1], explicit[1])
    assert len(implicit[2]) == len(explicit[2])
    for expected, actual in zip(implicit[2], explicit[2]):
        np.testing.assert_array_equal(expected, actual)


def test_skeleton_graph_one_iteration_preserves_source_partition():
    mesh = _box()
    nodes, edges, groups = get_mesh_skeleton_graph(
        mesh, max_iterations=np.int64(1), area_variation_factor=np.float64(0)
    )
    assert np.isfinite(nodes).all() and len(nodes) == len(groups)
    assert edges.shape[1] == 2 and np.all((edges >= 0) & (edges < len(nodes)))
    np.testing.assert_array_equal(np.sort(np.concatenate(groups)), np.arange(len(mesh[0])))


@pytest.mark.parametrize("value", [0, -1, 10001, 1.5, True])
def test_skeleton_graph_rejects_invalid_iteration_limit(value):
    with pytest.raises(ValueError, match="max_iterations"):
        get_mesh_skeleton_graph(_box(), max_iterations=value)


@pytest.mark.parametrize("value", [float("nan"), float("inf"), -0.01, 1.01, True, "0.01"])
def test_skeleton_graph_rejects_invalid_area_variation_factor(value):
    with pytest.raises(ValueError, match="area_variation_factor"):
        get_mesh_skeleton_graph(_box(), area_variation_factor=value)



def _assert_groups(groups,n):
    np.testing.assert_array_equal(np.sort(np.concatenate(groups)),np.arange(n))


def _assert_meso(snapshot,n):
    v,f,groups=snapshot
    assert v.shape==(len(v),3) and f.shape==(len(f),3) and np.isfinite(v).all()
    assert np.min(f)>=0 and np.max(f)<len(v)
    _assert_groups(groups,n)


def test_staged_geometry_and_nonmutating_explicit_conversion():
    v,f=_box()
    solver=SkeletonizationSolver((v,f))
    initial=solver.get_meso_skeleton()
    _assert_meso(initial,len(v))
    with pytest.raises(ValueError,match="Contract the meso"):
        solver.get_skeleton_graph()
    solver.contract_geometry()
    contracted=solver.get_meso_skeleton()
    _assert_meso(contracted,len(v))
    assert not np.allclose(initial[0],contracted[0])
    np.testing.assert_array_equal(initial[1],contracted[1])
    for a,b in zip(initial[2],contracted[2]):
        np.testing.assert_array_equal(a,b)
    nodes,edges,groups=solver.get_skeleton_graph()
    assert len(nodes)>0 and edges.shape[1]==2 and np.isfinite(nodes).all()
    _assert_groups(groups,len(v))
    after=solver.get_meso_skeleton()
    np.testing.assert_array_equal(contracted[0],after[0])
    np.testing.assert_array_equal(contracted[1],after[1])


def test_native_full_step_equals_composition_of_native_stages():
    v,f=_box()
    full=SkeletonizationSolver((v,f))
    explicit=SkeletonizationSolver((v,f))
    full.contract()
    explicit.contract_geometry()
    explicit.collapse_edges()
    explicit.split_faces()
    assert explicit.detect_degeneracies()>=0
    assert explicit.detect_degeneracies()==0
    a,b=full.get_meso_skeleton(),explicit.get_meso_skeleton()
    _assert_meso(a,len(v))
    _assert_meso(b,len(v))
    np.testing.assert_allclose(a[0],b[0],rtol=1e-12,atol=1e-12)
    np.testing.assert_array_equal(a[1],b[1])


def _box_with_tiny_edge():
    v,f=_box()
    v=np.vstack([v,[.04,0.,0.]])
    changed=[]
    for triangle in f:
        split=False
        for i in range(3):
            a,b,c=np.roll(triangle,-i)
            if {a,b}=={0,1}:
                changed.extend([[a,8,c],[8,b,c]])
                split=True
                break
        if not split:
            changed.append(triangle)
    return v,np.asarray(changed)


def test_short_edge_collapse_uses_native_threshold_and_provenance():
    v,f=_box_with_tiny_edge()
    zero=SkeletonizationSolver((v,f),is_medially_centered=False,min_edge_length=0.)
    short=SkeletonizationSolver((v,f),is_medially_centered=False,min_edge_length=.10)
    assert zero.collapse_edges()==0
    assert short.collapse_edges()>0
    snapshot=short.get_meso_skeleton()
    assert len(snapshot[0])<len(v)
    _assert_meso(snapshot,len(v))


def test_face_split_uses_native_angle_and_preserves_input_partition():
    v=np.array([[-1.,0.,0.],[1.,0.,0.],[0.,.22,0.],[0.,0.,.23]])
    f=np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]])
    off=SkeletonizationSolver((v,f),max_triangle_angle=179.)
    on=SkeletonizationSolver((v,f),max_triangle_angle=120.)
    assert off.split_faces()==0
    assert on.split_faces()>0
    result=on.get_meso_skeleton()
    assert len(result[0])>len(v)
    _assert_meso(result,len(v))
    with pytest.raises(ValueError,match="before local remeshing"):
        on.set_fixed_vertices([0])
    with pytest.raises(RuntimeError,match="geometry before"):
        on.contract_geometry()


def test_geometry_honors_native_fixed_point_and_rejects_pinned_full_step():
    v,f=_box()
    solver=SkeletonizationSolver((v,f))
    solver.set_fixed_vertices([0,0])
    solver.contract_geometry()
    meso,_,groups=solver.get_meso_skeleton()
    row=next(i for i,g in enumerate(groups) if 0 in g)
    np.testing.assert_allclose(meso[row],v[0],rtol=0,atol=1e-10)
    assert any(not np.allclose(meso[i],v[g[0]]) for i,g in enumerate(groups) if i!=row and len(g))
    with pytest.raises(ValueError,match="Pinned"):
        solver.contract()
    with pytest.raises(ValueError,match="integer"):
        solver.set_fixed_vertices([np.bool_(True)])


def test_medial_and_quality_weights_are_native_geometry_controls():
    v,f=_box()
    ordinary=SkeletonizationSolver((v,f),is_medially_centered=False,quality_speed_tradeoff=.1)
    quick=SkeletonizationSolver((v,f),is_medially_centered=False,quality_speed_tradeoff=.03)
    medial=SkeletonizationSolver((v,f),is_medially_centered=True,medially_centered_speed_tradeoff=.55)
    for solver in (ordinary,quick,medial):
        solver.contract_geometry()
    a,b,c=(solver.get_meso_skeleton()[0] for solver in (ordinary,quick,medial))
    assert not np.allclose(a,b)
    assert not np.allclose(a,c)
    assert np.isfinite(a).all() and np.isfinite(b).all() and np.isfinite(c).all()
    _,_,groups=get_mesh_skeleton_graph((v,f),quality_speed_tradeoff=.15,max_iterations=1)
    _assert_groups(groups,len(v))


@pytest.mark.parametrize("kwargs",[
    {"quality_speed_tradeoff":0.}, {"quality_speed_tradeoff":float("nan")},
    {"medially_centered_speed_tradeoff":-0.1}, {"is_medially_centered":1},
    {"max_triangle_angle":89.}, {"max_triangle_angle":181.}, {"min_edge_length":-1.},
])
def test_staged_parameter_guards(kwargs):
    with pytest.raises((TypeError,ValueError)):
        SkeletonizationSolver(_box(),**kwargs)
