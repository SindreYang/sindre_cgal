"""近退化面的选区、默认值与输入保护回归。"""
import numpy as np
import pytest

from sindre_cgal.repair import repair_almost_degenerate_faces


def two_patches(*, interior_tip=True):
    vertices = np.array([(0, 0, 0), (2, 0, 0), (1, .01, 0), (1, 1, 0)], dtype=float)
    faces = [(0, 1, 2), (0, 2, 3)]
    if interior_tip:
        faces.append((2, 1, 3))
    faces = np.array(faces, dtype=np.int32)
    return np.vstack((vertices, vertices + (10., 0., 0.))), np.vstack((faces, faces + 4))


def coordinate_faces(vertices, faces):
    return {tuple(sorted(map(tuple, tri))) for tri in vertices[faces]}


def test_selection_repairs_boundary_cap_without_touching_other_component():
    vertices, faces = two_patches()
    original_vertices, original_faces = vertices.copy(), faces.copy()
    out_v, out_f, complete = repair_almost_degenerate_faces(vertices, faces, face_indices=[0])
    assert complete is True
    assert coordinate_faces(out_v, out_f) == coordinate_faces(vertices, faces[1:])
    np.testing.assert_array_equal(vertices, original_vertices)
    np.testing.assert_array_equal(faces, original_faces)


def test_default_matches_explicit_cgal_defaults_and_full_selection():
    vertices, faces = two_patches()
    n_v, n_f, native = repair_almost_degenerate_faces(vertices, faces)
    s_v, s_f, selected = repair_almost_degenerate_faces(
        vertices, faces, face_indices=np.arange(len(faces), dtype=np.uint64),
        cap_threshold=-0.939692621, needle_threshold=4.0,
        collapse_length_threshold=0.0, flip_triangle_height_threshold=0.0,
    )
    assert native is selected is True
    assert coordinate_faces(n_v, n_f) == coordinate_faces(s_v, s_f)
    assert coordinate_faces(n_v, n_f) == coordinate_faces(vertices, faces[[1, 2, 4, 5]])


def test_empty_selection_is_unchanged_and_successful():
    vertices, faces = two_patches()
    out_v, out_f, complete = repair_almost_degenerate_faces(vertices, faces, face_indices=[])
    assert complete is True
    np.testing.assert_array_equal(out_v, vertices)
    np.testing.assert_array_equal(out_f, faces)


def test_boundary_tip_reports_incomplete_without_creating_nonmanifold_vertex():
    vertices, faces = two_patches(interior_tip=False)
    out_v, out_f, complete = repair_almost_degenerate_faces(vertices, faces, face_indices=[0])
    assert complete is False
    assert coordinate_faces(out_v, out_f) == coordinate_faces(vertices, faces)


def test_height_gate_leaves_interior_tip_cap_when_too_tall():
    vertices, faces = two_patches()
    out_v, out_f, _ = repair_almost_degenerate_faces(
        vertices, faces, face_indices=[0], flip_triangle_height_threshold=.005
    )
    assert coordinate_faces(out_v, out_f) == coordinate_faces(vertices, faces)


@pytest.mark.parametrize("kwargs", [
    {"face_indices": [-1]}, {"face_indices": [6]}, {"face_indices": [0, 0]},
    {"face_indices": [True]}, {"face_indices": [0.1]}, {"face_indices": [[0]]},
    {"cap_threshold": .1}, {"needle_threshold": .8},
    {"collapse_length_threshold": -1}, {"flip_triangle_height_threshold": np.inf},
])
def test_invalid_parameters(kwargs):
    with pytest.raises(ValueError):
        repair_almost_degenerate_faces(*two_patches(), **kwargs)
