"""CGAL PMP 修复细分接口，验证索引、数据不变性及原生差异。"""

import numpy as np
import pytest

from sindre_cgal.repair import (
    clean_polygon_soup,
    duplicate_nonmanifold_vertices,
    get_mesh_shell_orientations,
    get_nonmanifold_halfedges,
    get_volume_components,
    has_self_intersections,
    is_nonmanifold_vertex,
    merge_reversible_mesh_components,
    orient_mesh_shells,
    orient_triangle_soup_from_reference,
    orient_triangle_soup_with_duplication,
    repair_exact_degenerate_faces,
    reverse_selected_mesh_faces,
    stitch_mesh_borders,
)


def _tetra():
    return np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]]), np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])


def _two_shells(second, reverse_inner=False):
    v, f = _tetra()
    return np.vstack((v, second(v))), np.vstack((f, f[:, [0, 2, 1]] + 4 if reverse_inner else f + 4))


def _nested(reverse_inner=False):
    return _two_shells(lambda v: 0.2 * v + 0.15, reverse_inner)


def _stitch_fixture(reverse_second=False):
    v = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 0, 0], [0, 0, 0], [1, -1, 0.0]])
    f = np.array([[0, 1, 2], [4, 3, 5] if reverse_second else [3, 4, 5]])
    return v, f


def _pinched_vertex():
    v = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0.0]])
    f = np.array([[0, 1, 2], [0, 3, 4]])
    return v, f


def _triangle_normals(vertices, faces):
    a, b, c = np.transpose(vertices[faces], (1, 0, 2))
    return np.cross(b - a, c - a)


@pytest.mark.parametrize("policy,count", [("keep_one", 2), ("erase_all", 1), ("keep_one_if_odd", 1)])
def test_varying_polygon_arities_and_duplicate_policies(policy, count):
    v = [[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [3, 0, 0], [3, 1, 0], [9, 9, 9]]
    adj, lines = clean_polygon_soup(v, [[0, 1, 2, 3], [1, 2, 3, 0], [1, 4, 5]], duplicate_policy=policy)
    assert len(lines) == count
    assert sorted(map(len, lines)) == ([3, 4] if count == 2 else [3])
    assert not np.any(np.all(adj == [9, 9, 9], axis=1))


def test_polygon_odd_duplicate_policy_keeps_a_representative():
    v = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]]
    faces = [[0, 1, 2, 3], [1, 2, 3, 0], [2, 3, 0, 1]]
    vertices, polygons = clean_polygon_soup(v, faces, duplicate_policy="keep_one_if_odd")
    assert len(polygons) == 1 and len(polygons[0]) == 4
    assert set(map(tuple, vertices[polygons[0]])) == set(map(tuple, v))
    assert len(clean_polygon_soup(v, faces, duplicate_policy="erase_all")[1]) == 0


def test_polygon_reversed_duplicate_toggles_orientation():
    v = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
    two_quads = [[0, 1, 2, 3], [0, 3, 2, 1]]
    assert len(clean_polygon_soup(v, two_quads)[1]) == 2
    assert len(clean_polygon_soup(v, two_quads, require_same_orientation=False)[1]) == 1
    with pytest.raises(ValueError, match="out of range"):
        clean_polygon_soup(v, [[0, 1, 2**32]])


def test_soup_orientation_duplication_tracks_source_faces():
    v = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1.0]])
    f = np.array([[0, 1, 2], [1, 0, 3], [0, 1, 4]])
    new_v, new_f, source = orient_triangle_soup_with_duplication(v, f)
    assert len(new_v) > len(v)
    np.testing.assert_array_equal(np.sort(source[new_f], axis=1), np.sort(f, axis=1))
    np.testing.assert_array_equal(new_v, v[source])
    assert len(np.unique(new_f, axis=0)) == len(f)


@pytest.mark.parametrize("use_mesh", [False, True])
def test_soup_aligns_with_closest_reference(use_mesh):
    rv = np.array([[0, 0, 0], [3, 0, 0], [0, 3, 0], [10, 0, 0], [13, 0, 0], [10, 3, 0.0]])
    rf = np.array([[0, 1, 2], [3, 5, 4]])
    v = rv + [0.1, 0.15, 0.2]
    # 输入的右侧面已经同向，左侧反向，面行与参考顺序不同。
    f = np.array([[3, 5, 4], [0, 2, 1]])
    original = f.copy()
    aligned = orient_triangle_soup_from_reference(v, f, rv, rf, reference_is_mesh=use_mesh)
    np.testing.assert_array_equal(np.sort(aligned, axis=1), np.sort(f, axis=1))
    np.testing.assert_array_equal(np.sign(_triangle_normals(v, aligned)[:, 2]), [-1, 1])
    np.testing.assert_array_equal(f, original)


def test_degenerate_reference_is_not_silently_accepted():
    with pytest.raises(ValueError, match="nondegenerate reference|nondegenerate triangle"):
        orient_triangle_soup_from_reference(np.eye(3), [[0, 1, 2]], np.zeros((3, 3)), [[0, 1, 2]])


def test_automatic_stitch_across_rings_uses_matching_direction():
    v, f = _stitch_fixture()
    v_out, f_out, count = stitch_mesh_borders(v, f)
    assert (len(v_out), len(f_out), count) == (4, 2, 1)
    assert np.all(_triangle_normals(v_out, f_out)[:, 2] > 0)
    np.testing.assert_array_equal(f, [[0, 1, 2], [3, 4, 5]])


def test_automatic_stitch_can_limit_connected_component_or_ring():
    v, f = _stitch_fixture()
    for opts in ({"boundary_edge": [0, 1]}, {"per_component": True}):
        v_out, f_out, count = stitch_mesh_borders(v, f, **opts)
        assert (len(v_out), len(f_out), count) == (6, 2, 0)
    with pytest.raises(ValueError, match="not in input mesh"):
        stitch_mesh_borders(v, f, boundary_edge=[0, 4])


def test_reversible_stitch_reorients_without_changing_face_count():
    v, f = _stitch_fixture(reverse_second=True)
    assert stitch_mesh_borders(v, f)[2] == 0
    result_v, result_f = merge_reversible_mesh_components(v, f, max_faces=1)
    assert (len(result_v), len(result_f)) == (4, 2)
    normals = _triangle_normals(result_v, result_f)[:, 2]
    assert normals[0] * normals[1] > 0


def test_exact_degenerate_policy_over_whole_or_selected_faces():
    v = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 0, 0], [5, 0, 0], [6, 0, 0], [7, 0, 0.0]])
    f = np.array([[0, 1, 2], [1, 3, 2], [4, 5, 6]])
    none_v, none_f, complete = repair_exact_degenerate_faces(v, f, face_indices=[])
    assert complete
    np.testing.assert_array_equal(v[f], none_v[none_f])
    for opts in ({}, {"face_indices": [1]}, {"edge_indices": [[1, 3]]}):
        vv, ff, status = repair_exact_degenerate_faces(v, f, **opts)
        assert isinstance(status, bool)
        normals = _triangle_normals(vv, ff)
        assert np.any(np.linalg.norm(normals, axis=1) > 0)
        # 候选范围以外的共线面不能因为选边修复而消失。
        if opts:
            assert np.any(np.all(vv[ff, 0] >= 5, axis=1))
        if status and not opts:
            assert np.all(np.linalg.norm(normals, axis=1) > 0)


def test_exact_repair_removes_selected_zero_edge_or_collinear_face_only():
    v = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 0., 0.],
                  [5., 0., 0.], [6., 0., 0.], [7., 0., 0.]])
    f = np.array([[4, 5, 6], [0, 1, 2], [1, 3, 2]])
    original = v.copy(), f.copy()

    def triangles(vertices, rows):
        return {tuple(sorted(map(tuple, tri))) for tri in vertices[rows]}

    # 两种退化分属不同局部；选择一种不能顺便清理另一种。
    for selection, expected in (({"edge_indices": [[3, 1]]}, [0, 1]),
                                ({"face_indices": [0]}, [1, 2])):
        repaired_v, repaired_f, complete = repair_exact_degenerate_faces(v, f, **selection)
        assert complete is True and len(repaired_f) == 2
        assert triangles(repaired_v, repaired_f) == triangles(v, f[expected])
    repaired_v, repaired_f, complete = repair_exact_degenerate_faces(v, f)
    assert complete is True and len(repaired_f) == 1
    assert triangles(repaired_v, repaired_f) == triangles(v, f[[1]])
    np.testing.assert_array_equal(v, original[0])
    np.testing.assert_array_equal(f, original[1])


def test_exact_degenerate_rejects_invalid_or_combined_selection():
    v, f = _tetra()
    with pytest.raises(ValueError, match="mutually exclusive"):
        repair_exact_degenerate_faces(v, f, face_indices=[0], edge_indices=[[0, 1]])
    with pytest.raises(ValueError, match="index out of range"):
        repair_exact_degenerate_faces(v, f, face_indices=[2**32])
    with pytest.raises(ValueError, match="distinct indices"):
        repair_exact_degenerate_faces(v, [[0, 0, 1]])


def test_nonmanifold_representatives_and_point_predicate():
    v, f = _pinched_vertex()
    reps = get_nonmanifold_halfedges(v, f)
    assert len(reps) and reps.shape[1] == 3
    assert np.all(reps[:, 1] == 0)
    assert is_nonmanifold_vertex(v, f, 0)
    assert not is_nonmanifold_vertex(v, f, 1)
    with pytest.raises(ValueError, match="out of range"):
        is_nonmanifold_vertex(v, f, 2**32)


def test_nonmanifold_dup_map_and_output_constraints():
    v, f = _pinched_vertex()
    vv, ff, origins, copies, mask = duplicate_nonmanifold_vertices(v, f, constrained_vertices=[1], return_details=True)
    assert len(vv) == len(v) + 1
    assert len(copies) == 1 and copies[0][0] == 0
    np.testing.assert_array_equal(vv, v[origins])
    np.testing.assert_array_equal(origins[ff], f)
    assert mask.dtype == np.bool_ and mask[1] and np.all(mask[copies[0]]) and not mask[2]
    assert len(get_nonmanifold_halfedges(vv, ff)) == 0
    simple_v, simple_f = duplicate_nonmanifold_vertices(v, f)
    np.testing.assert_array_equal(simple_v[simple_f], vv[ff])


def test_nonmanifold_three_sectors_duplicate_to_independent_topological_vertices():
    v = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [-1., 0., 0.],
                  [0., -1., 0.], [0., 0., 1.], [1., 1., 1.]])
    f = np.array([[0, 1, 2], [0, 3, 4], [0, 5, 6]])
    reps = get_nonmanifold_halfedges(v, f)
    assert reps.shape[0] and np.all(reps[:, 1] == 0)
    assert np.all(np.isin(reps[:, 0], f[:, 1:].ravel()))
    for src, dst, face in reps:
        if face >= 0:
            assert (int(src), int(dst)) in set(zip(f[face], np.roll(f[face], -1)))

    out_v, out_f, origin, groups, mask = duplicate_nonmanifold_vertices(
        v, f, constrained_vertices=[2], return_details=True,
    )
    centers = out_f[:, 0]
    assert len(out_v) == len(v) + 2 and len(np.unique(centers)) == 3
    assert len(groups) == 1 and set(groups[0]) == set(centers)
    np.testing.assert_array_equal(origin[out_f], f)
    np.testing.assert_array_equal(out_v, v[origin])
    assert mask[2] and np.all(mask[centers]) and not mask[1]
    assert not len(get_nonmanifold_halfedges(out_v, out_f))


@pytest.mark.parametrize("outward", [True, False])
def test_orient_closed_components_independently(outward):
    v, f = _two_shells(lambda x: x + [3, 0, 0], reverse_inner=True)
    old = f.copy()
    corrected = orient_mesh_shells(v, f, outward=outward)
    np.testing.assert_array_equal(corrected[:, 0], f[:, 0])
    rows, flags = get_mesh_shell_orientations(v, corrected)
    np.testing.assert_array_equal(flags[rows], np.full(len(f), outward))
    np.testing.assert_array_equal(f, old)


@pytest.mark.parametrize("outer_direction", [True, False])
def test_orient_nested_boundary_flips_cavity(outer_direction):
    v, f = _nested()
    corrected = orient_mesh_shells(v, f, nested=True, outward=outer_direction)
    ids, outward = get_mesh_shell_orientations(v, corrected)
    np.testing.assert_array_equal(outward[ids], [outer_direction] * 4 + [not outer_direction] * 4)


def test_selected_reversal_rejects_partial_connected_selection():
    v, f = _nested()
    flipped = reverse_selected_mesh_faces(v, f, [0, 1, 2, 3])
    np.testing.assert_array_equal(flipped[:4], f[:4, [0, 2, 1]])
    np.testing.assert_array_equal(flipped[4:], f[4:])
    with pytest.raises(ValueError, match="whole connected"):
        reverse_selected_mesh_faces(v, f, [1])


def test_volume_labels_and_nesting_without_orientation():
    v, f = _nested()
    out = get_volume_components(v, f, respect_orientation=False)
    outer, inner = out["face_shell_ids"][[0, 4]]
    assert outer != inner and out["is_outward"] is None
    np.testing.assert_array_equal(out["face_volume_ids"], np.zeros(len(f)))
    np.testing.assert_array_equal(out["nesting_levels"][[outer, inner]], [0, 1])
    np.testing.assert_array_equal(out["parents"][inner], [outer])
    np.testing.assert_array_equal(out["volume_status"], ["valid"])


def test_volume_reports_incompatible_shell_and_original_orientation():
    v, f = _nested()
    out = get_volume_components(v, f)
    np.testing.assert_array_equal(out["is_outward"], [True, True])
    assert out["face_volume_ids"][0] != out["face_volume_ids"][4]
    assert out["volume_status"][out["face_volume_ids"][4]] == "incompatible_orientation"
    good_v, good_f = _nested(reverse_inner=True)
    assert get_volume_components(good_v, good_f)["volume_status"].tolist() == ["valid"]


def test_crossing_shells_keep_native_shell_ids():
    v, f = _two_shells(lambda x: x + [0.2, 0.15, 0.1])
    with pytest.raises(ValueError, match="Intersection diagnostics"):
        get_volume_components(v, f)
    out = get_volume_components(v, f, check_intersections=True)
    assert out["shell_pairs"].tolist() == [sorted(out["face_shell_ids"][[0, 4]])]
    assert set(out["volume_status"]) == {"volume_intersection"}


def test_distinguish_single_self_crossing_shell_from_two_shell_contact():
    v = np.array([[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0], [2, 0.3, -0.5], [0, 0, -1]])
    f = np.array([[4, i, (i + 1) % 4] for i in range(4)] + [[5, (i + 1) % 4, i] for i in range(4)])
    assert has_self_intersections(v, f)
    out = get_volume_components(v, f, check_intersections=True)
    assert out["volume_status"].tolist() == ["self_intersection"]
    assert out["shell_pairs"].shape == (0, 2)
    assert out["is_outward"] is None


def test_open_shell_and_isolated_vertex_rejected_for_volume_operations():
    v, f = _tetra()
    for fn in (get_volume_components, orient_mesh_shells, get_mesh_shell_orientations):
        with pytest.raises(ValueError, match="nonempty closed"):
            fn(v, f[:-1])
        with pytest.raises(ValueError, match="isolated"):
            fn(np.vstack((v, [2, 2, 3])), f)
