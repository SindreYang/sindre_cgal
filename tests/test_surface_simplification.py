import numpy as np
import pytest

from compas_cgal.simplification import simplify_mesh


def _grid(n=7):
    vertices = np.array([(x, y, 0.0) for y in range(n) for x in range(n)])
    faces = []
    for y in range(n - 1):
        for x in range(n - 1):
            a = y * n + x
            faces.extend(((a, a + 1, a + n + 1), (a, a + n + 1, a + n)))
    return vertices, np.asarray(faces)


def _edge_counts(faces):
    edges = np.sort(np.concatenate((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [0, 2]])), axis=1)
    return np.unique(edges, axis=0, return_counts=True)


def _geometry_edges(vertices, edges):
    return {tuple(sorted((tuple(vertices[a]), tuple(vertices[b])))) for a, b in edges}


def test_simplify_reduces_grid_and_preserves_boundary_and_features():
    V, F = _grid()
    feature = [(23, 24)]
    v, f = simplify_mesh((V, F), 0.62, feature_edges=feature)
    before, bc = _edge_counts(F)
    after, ac = _edge_counts(f)
    assert 0 < len(f) < len(F)
    assert f.min() >= 0 and f.max() < len(v)
    assert len(after) <= int(np.ceil(len(before) * 0.62))
    assert _geometry_edges(V, before[bc == 1]) == _geometry_edges(v, after[ac == 1])
    assert _geometry_edges(V, feature) <= _geometry_edges(v, after)
    assert np.all(np.cross(v[f[:, 1]] - v[f[:, 0]], v[f[:, 2]] - v[f[:, 0]])[:, 2] > 0)


def test_simplify_ratio_one_keeps_input_geometry():
    V, F = _grid()
    v, f = simplify_mesh((V, F), 1)
    np.testing.assert_array_equal(v, V)
    np.testing.assert_array_equal(np.sort(f, axis=1), np.sort(F, axis=1))


def test_simplify_all_edges_protected_is_valid_unmet_budget():
    V, F = _grid(3)
    edges, _ = _edge_counts(F)
    v, f = simplify_mesh((V, F), 0.1, feature_edges=edges)
    np.testing.assert_array_equal(v, V)
    np.testing.assert_array_equal(np.sort(f, axis=1), np.sort(F, axis=1))


@pytest.mark.parametrize("ratio", [0, 1.1, np.nan])
def test_simplify_rejects_invalid_edge_ratio(ratio):
    with pytest.raises(ValueError, match="Edge ratio"):
        simplify_mesh(_grid(), ratio)


@pytest.mark.parametrize("edges", [[(0, 48)], [(0, 2**32)], [(0.0, 1.0)]])
def test_simplify_rejects_missing_or_invalid_feature_edges(edges):
    with pytest.raises(ValueError, match="[Ff]eature edge"):
        simplify_mesh(_grid(), 0.7, feature_edges=edges)


def test_simplify_rejects_empty_mesh_and_isolated_vertex():
    V, F = _grid(3)
    with pytest.raises(ValueError, match="nonempty"):
        simplify_mesh((np.empty((0, 3)), []), 0.5)
    with pytest.raises(ValueError, match="[Ii]solated|valid triangle mesh"):
        simplify_mesh((np.vstack((V, [[10, 10, 10]])), F), 0.5)
