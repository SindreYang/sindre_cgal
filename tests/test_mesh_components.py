"""PMP 约束拓扑的原面行号、预览和分片合同。"""

import numpy as np
import pytest

from sindre_cgal.measure import filter_mesh_components
from sindre_cgal.measure import get_face_component_ids
from sindre_cgal.measure import get_feature_incident_patches
from sindre_cgal.measure import split_mesh_face_patches


_MESH = (
    np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.],
              [3., 0., 0.], [4., 0., 0.], [3., 1., 0.]]),
    np.array([[0, 1, 2], [1, 0, 3], [4, 5, 6]], dtype=np.int32),
)


@pytest.mark.parametrize("barriers", [{"constrained_edges": [[1, 0]]}, {"sharp_angle": 30.}])
def test_explicit_sharp_and_default_component_labels(barriers):
    np.testing.assert_array_equal(get_face_component_ids(_MESH), [0, 0, 1])
    np.testing.assert_array_equal(get_face_component_ids(_MESH, **barriers), [0, 1, 2])
    np.testing.assert_array_equal(get_face_component_ids(_MESH, sharp_angle=120.), [0, 0, 1])


def test_seed_select_remove_and_original_row_mapping():
    v, f = _MESH
    (out_v, out_f), vort, faces = filter_mesh_components(_MESH, seed_faces=[1])
    np.testing.assert_array_equal(faces, [0, 1])
    np.testing.assert_array_equal(out_v, v[vort])
    np.testing.assert_array_equal(vort[out_f], f[faces])
    (_, _), rows, faces = filter_mesh_components(_MESH, components=[0], invert=True)
    np.testing.assert_array_equal(rows, [4, 5, 6])
    np.testing.assert_array_equal(faces, [2])
    (_, _), _, faces = filter_mesh_components(_MESH, seed_faces=[1], constrained_edges=[[0, 1]])
    np.testing.assert_array_equal(faces, [1])
    np.testing.assert_array_equal(v, _MESH[0])
    np.testing.assert_array_equal(f, _MESH[1])


def test_native_top_k_and_min_size_use_exact_requested_count_or_weights():
    _, _, a = filter_mesh_components(_MESH, keep_largest=1)
    _, _, b = filter_mesh_components(_MESH, keep_largest=1, face_weights=[1., 1., 5.])
    _, _, c = filter_mesh_components(_MESH, min_size=2)
    _, _, d = filter_mesh_components(_MESH, min_size=3., face_weights=[1., 1., 5.])
    _, _, e = filter_mesh_components(_MESH, min_size=2., face_weights=[1., 1., 5.])
    np.testing.assert_array_equal(a, [0, 1])
    np.testing.assert_array_equal(b, [2])
    np.testing.assert_array_equal(c, [0, 1])
    np.testing.assert_array_equal(d, [2])
    np.testing.assert_array_equal(e, [0, 1, 2])


def test_dry_run_zero_is_safe_and_reports_the_same_original_face_rows():
    np.testing.assert_array_equal(filter_mesh_components(_MESH, keep_largest=0, dry_run=True), [0, 1, 2])
    np.testing.assert_array_equal(filter_mesh_components(_MESH, keep_largest=1, dry_run=True), [2])
    np.testing.assert_array_equal(filter_mesh_components(_MESH, min_size=2, dry_run=True), [2])
    np.testing.assert_array_equal(filter_mesh_components(_MESH, components=[0], invert=True, dry_run=True), [0, 1])
    (ov, of), iv, jf = filter_mesh_components(_MESH, keep_largest=0)
    assert ov.shape == of.shape == (0, 3) and not iv.size and not jf.size


def test_fractional_weighted_preview_agrees_with_selection_in_original_face_order():
    v, f = _MESH[0].copy(), _MESH[1][[2, 1, 0]].copy()
    weights = np.array([1.25, .125, .625])
    originals = v.copy(), f.copy(), weights.copy()
    options = {"face_weights": weights, "keep_largest": 1}
    np.testing.assert_array_equal(filter_mesh_components((v, f), dry_run=True, **options), [1, 2])
    (out_v, out_f), vertex_rows, face_rows = filter_mesh_components((v, f), **options)
    np.testing.assert_array_equal(face_rows, [0])
    np.testing.assert_array_equal(out_v, v[vertex_rows])
    np.testing.assert_array_equal(vertex_rows[out_f], f[face_rows])

    # 同一分量的 0.125 + 0.625 达到门槛时保留；只抬高一个 ULP 即删除。
    np.testing.assert_array_equal(filter_mesh_components(
        (v, f), min_size=.75, face_weights=weights, dry_run=True,
    ), [])
    np.testing.assert_array_equal(filter_mesh_components(
        (v, f), min_size=np.nextafter(.75, 1.), face_weights=weights, dry_run=True,
    ), [1, 2])
    for after, before in zip((v, f, weights), originals):
        np.testing.assert_array_equal(after, before)


def test_nonmanifold_selection_can_be_previewed_but_is_not_mutated():
    v = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [-1., 0., 0.], [0., -1., 0.]]
    f = [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 1]]
    constraints = [[0, i] for i in range(1, 5)]
    result = filter_mesh_components((v, f), seed_faces=[0, 2], constrained_edges=constraints, dry_run=True)
    np.testing.assert_array_equal(result, [1, 3])
    with pytest.raises(ValueError, match="nonmanifold|topology"):
        filter_mesh_components((v, f), seed_faces=[0, 2], constrained_edges=constraints)


def test_feature_vertices_only_and_exact_external_patch_numbers():
    offsets, patches = get_feature_incident_patches(_MESH, [5, 8, 14], [[1, 0]])
    np.testing.assert_array_equal(offsets, [0, 2, 4, 4, 4, 4, 4, 4])
    np.testing.assert_array_equal(patches, [5, 8, 5, 8])
    offsets, patches = get_feature_incident_patches(_MESH, [5, 5, 14], [[2, 0], [1, 0]])
    np.testing.assert_array_equal(offsets, [0, 1, 2, 3, 3, 3, 3, 3])
    np.testing.assert_array_equal(patches, [5, 5, 5])


def test_split_external_patch_preserves_empty_slots_and_face_cardinality():
    patches = split_mesh_face_patches(_MESH, [0, 3, 3])
    assert len(patches) == 4
    assert [len(faces) for _, faces in patches] == [1, 0, 0, 2]
    assert patches[1][0].shape == patches[1][1].shape == (0, 3)
    def triangles(vertices, rows):
        return {tuple(sorted(map(tuple, tri))) for tri in vertices[rows]}

    for (v, faces), expected in zip(patches, ([0], [], [], [1, 2])):
        assert triangles(v, faces) == triangles(_MESH[0], _MESH[1][expected])
    assert split_mesh_face_patches((np.empty((0, 3)), []), []) == []


@pytest.mark.parametrize("kw", [
    {"components": [2]}, {"seed_faces": [3]}, {"keep_largest": -1},
    {"min_size": -1}, {"keep_largest": 1, "face_weights": [1., -1., 1.]},
    {"components": [0], "constrained_edges": [[1, 4]]},
])
def test_component_invalid_applications_fail(kw):
    with pytest.raises(ValueError):
        filter_mesh_components(_MESH, **kw)
