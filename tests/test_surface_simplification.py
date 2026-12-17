import numpy as np
import pytest

from sindre_cgal.simplification import simplify_mesh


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


def test_simplify_face_budget_uses_live_face_count_and_preserves_features():
    V, F = _grid()
    feature = [(23, 24)]
    v, f = simplify_mesh((V, F), target_face_count=np.int64(50), feature_edges=feature)
    before, bc = _edge_counts(F)
    after, ac = _edge_counts(f)
    # With all border edges protected, legal interior collapses remove two faces.
    assert len(f) == 50
    assert _geometry_edges(V, before[bc == 1]) == _geometry_edges(v, after[ac == 1])
    assert _geometry_edges(V, feature) <= _geometry_edges(v, after)


def test_simplify_odd_face_budget_may_stop_one_face_below():
    V, F = _grid()
    _, f = simplify_mesh((V, F), target_face_count=51)
    assert len(f) == 50


@pytest.mark.parametrize("extra", [0, 100])
def test_simplify_face_budget_at_or_above_initial_count_is_noop(extra):
    V, F = _grid(3)
    v, f = simplify_mesh((V, F), target_face_count=len(F) + extra)
    np.testing.assert_array_equal(v, V)
    np.testing.assert_array_equal(np.sort(f, axis=1), np.sort(F, axis=1))


def test_simplify_face_budget_is_best_effort_with_protected_edges():
    V, F = _grid(3)
    edges, _ = _edge_counts(F)
    v, f = simplify_mesh((V, F), target_face_count=1, feature_edges=edges)
    np.testing.assert_array_equal(v, V)
    np.testing.assert_array_equal(np.sort(f, axis=1), np.sort(F, axis=1))


@pytest.mark.parametrize("count", [0, -1, True, np.bool_(True), 1.0, "6", 2**31])
def test_simplify_rejects_invalid_face_budget(count):
    with pytest.raises(ValueError, match="target_face_count"):
        simplify_mesh(_grid(), target_face_count=count)


@pytest.mark.parametrize("kw", [{}, {"edge_ratio": .5, "target_face_count": 30}])
def test_simplify_requires_exactly_one_budget(kw):
    with pytest.raises(ValueError, match="exactly one"):
        simplify_mesh(_grid(), **kw)


def test_native_count_and_ratio_modes_require_strictly_below_threshold():
    v, f = _grid()
    initial_edges, _ = _edge_counts(f)
    default_v, default_f = simplify_mesh((v, f), .5)
    strict_v, strict_f = simplify_mesh((v, f), .5, strict_stop=True)
    exact_v, exact_f = simplify_mesh((v, f), target_edge_count=len(initial_edges)//2)
    assert len(_edge_counts(default_f)[0]) == len(initial_edges)//2
    assert len(_edge_counts(strict_f)[0]) < len(initial_edges)//2
    assert len(_edge_counts(exact_f)[0]) == len(_edge_counts(strict_f)[0])
    _, strict_face_f = simplify_mesh((v, f), target_face_count=50, strict_stop=True)
    _, face_ratio_f = simplify_mesh((v, f), face_ratio=.5)
    assert len(strict_face_f) == 48
    assert len(face_ratio_f) < len(f)/2


def test_candidate_edge_length_stop_and_original_lindstrom_turk_default():
    v, f = _grid()
    out_v, out_f = simplify_mesh((v, f), max_edge_length=.9, policy="length_midpoint")
    np.testing.assert_array_equal(out_v, v)
    np.testing.assert_array_equal(np.sort(out_f, axis=1), np.sort(f, axis=1))
    default = simplify_mesh((v, f), target_face_count=50)
    weighted = simplify_mesh((v, f), target_face_count=50, lindstrom_turk_weights=(.5, .5, 0))
    for before, after in zip(default, weighted):
        np.testing.assert_allclose(before, after)


@pytest.mark.parametrize("policy", [
    "length_midpoint", "qem_plane", "qem_plane_probabilistic",
    "qem_triangle", "qem_triangle_probabilistic", "qem_plane_line",
])
def test_native_simplification_policy_families_and_locked_features(policy):
    v, f = _grid(6)
    vv = v.copy()
    vv[:, 2] = .06*np.sin(v[:, 0])*np.sin(v[:, 1])
    feature = [[14, 15]]
    out_v, out_f = simplify_mesh((vv, f), target_face_count=38, policy=policy, feature_edges=feature)
    assert np.isfinite(out_v).all() and 0 < len(out_f) < len(f)
    edges, counts = _edge_counts(out_f)
    before, bc = _edge_counts(f)
    assert _geometry_edges(vv, feature) <= _geometry_edges(out_v, edges)
    assert _geometry_edges(vv, before[bc == 1]) == _geometry_edges(out_v, edges[counts == 1])


@pytest.mark.parametrize("placement_distance", [None, .125])
def test_exact_feature_geometry_survives_both_placement_adapters(placement_distance):
    v, f = _grid()
    v = v.astype(np.float64)
    # 不能只比输入行或平面支撑。角点的二进制精确 z 坐标各不相同。
    v[:, 2] = ((v[:, 0] + 3*v[:, 1]) % 5) / 64
    features = [[23, 24], [24, 31]]
    out_v, out_f = simplify_mesh((v, f), target_face_count=48, feature_edges=features,
                                 policy="length_midpoint", placement_distance=placement_distance)
    assert 0 < len(out_f) < len(f)
    edges, counts = _edge_counts(out_f)
    before, before_counts = _edge_counts(f)
    assert _geometry_edges(v, features) <= _geometry_edges(out_v, edges)
    assert _geometry_edges(v, before[before_counts == 1]) == _geometry_edges(out_v, edges[counts == 1])


def test_qem_plane_line_normals_and_boundary_weights():
    v, f = _grid()
    normals = np.tile([0., 0., 3.], (len(v), 1))
    out_v, out_f = simplify_mesh(
        (v, f), target_face_count=40, policy="qem_plane_line",
        normals=normals, line_weight=.05, discontinuity_multiplier=90.,
    )
    assert 0 < len(out_f) < len(f) and np.isfinite(out_v).all()
    assert np.allclose(out_v[:, 2], 0.)


@pytest.mark.parametrize("preserve_normals", [True, False])
def test_native_envelope_filter_and_bounded_placement_with_optional_normals(preserve_normals):
    v, f = _grid()
    out_v, out_f = simplify_mesh(
        (v, f), target_face_count=48, policy="length_midpoint", envelope_distance=.15,
        placement_distance=.09, preserve_normals=preserve_normals,
    )
    assert 0 < len(out_f) < len(f)
    assert np.allclose(out_v[:, 2], 0.)
    assert out_v[:, :2].min() >= -.09 and out_v[:, :2].max() <= 6.09


def test_native_relaxed_order_keeps_topology_and_respects_constraints():
    v, f = _grid()
    out_v, out_f = simplify_mesh(
        (v, f), target_face_count=48, policy="length_midpoint",
        relaxed_order=True, feature_edges=[[23, 24]],
    )
    edges, counts = _edge_counts(out_f)
    before, bcounts = _edge_counts(f)
    assert 0 < len(out_f) < len(f)
    assert counts.max() <= 2
    assert _geometry_edges(v, [[23, 24]]) <= _geometry_edges(out_v, edges)
    assert _geometry_edges(v, before[bcounts == 1]) == _geometry_edges(out_v, edges[counts == 1])


def _asymmetric_grid_with_one_short_edge(z=0.):
    vertices, faces = _grid(5)
    vertices[7] = (1.25, 1., z)
    return vertices, faces


def test_edge_length_equal_to_threshold_collapses_to_analytic_midpoint():
    v, f = _asymmetric_grid_with_one_short_edge()
    below = np.nextafter(.25, 0.)
    a, b = simplify_mesh((v, f), max_edge_length=below, policy="length_midpoint")
    np.testing.assert_array_equal(a, v)
    np.testing.assert_array_equal(np.sort(b, axis=1), np.sort(f, axis=1))
    a, b = simplify_mesh((v, f), max_edge_length=.25, policy="length_midpoint")
    assert len(a) == len(v) - 1 and len(b) == len(f) - 2
    assert np.any(np.all(a == [1.125, 1., 0.], axis=1))
    assert not np.any(np.all(a == v[6], axis=1)) and not np.any(np.all(a == v[7], axis=1))


@pytest.mark.parametrize("with_normal_filter", [False, True])
def test_envelope_rejects_new_faces_even_when_the_midpoint_satisfies_placement_bound(with_normal_filter):
    v, f = _asymmetric_grid_with_one_short_edge(z=.125)
    options = dict(max_edge_length=.375, policy="length_midpoint", placement_distance=.005)
    a, b = simplify_mesh((v, f), **options)
    assert len(b) == len(f) - 2
    # 中点本身在原有边上；合并后左侧三角的重心却离原面 .0625 / 3。
    triangle = {(0., 0., 0.), (0., 1., 0.), (1.125, 1., .0625)}
    assert triangle in [set(map(tuple, tri)) for tri in a[b]]
    q = np.mean(sorted(triangle), axis=0)
    assert q[0] < 1. and q[2] > .01
    limited_v, limited_f = simplify_mesh(
        (v, f), envelope_distance=.01, preserve_normals=with_normal_filter, **options,
    )
    np.testing.assert_array_equal(limited_v, v)
    np.testing.assert_array_equal(np.sort(limited_f, axis=1), np.sort(f, axis=1))


@pytest.mark.parametrize("kw", [
    {"policy": "unknown"}, {"lindstrom_turk_weights": [0., 0., 0.]},
    {"lindstrom_turk_weights": [.5, 2., 0.]}, {"preserve_normals": False},
    {"envelope_distance": 0.}, {"placement_distance": float("inf")},
    {"policy": "qem_plane", "line_weight": .1}, {"policy": "qem_plane_line", "normals": np.zeros((49, 3))},
])
def test_optional_policies_reject_invalid_values(kw):
    with pytest.raises(ValueError):
        simplify_mesh(_grid(), target_face_count=40, **kw)
