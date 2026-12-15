import numpy as np
import pytest
from sindre_cgal.skeletonization import get_mesh_skeleton_graph, mesh_skeleton, mesh_skeleton_with_mapping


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
