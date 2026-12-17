"""测试尺度空间 Alpha 建面，不与独立的 AlphaShape3D 查询混用。"""
from collections import Counter

import numpy as np
import pytest

from sindre_cgal.reconstruction import scale_space_surface_reconstruction


TETRA = np.vstack((np.zeros(3), np.eye(3)))


def run_alpha(points=TETRA, **kwargs):
    return scale_space_surface_reconstruction(points, mesher="alpha_shape", **kwargs)


def face_keys(faces):
    return [tuple(sorted(face)) for face in faces]


def test_alpha_radius_is_length_and_volume_faces_point_outwards():
    vertices, faces = run_alpha(smoothing_radius=0.1, alpha_radius=0.9)
    np.testing.assert_array_equal(vertices, TETRA)
    assert len(set(face_keys(faces))) == len(faces) == 4
    tri = vertices[faces]
    normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    assert np.all(np.einsum("ij,ij->i", normals, tri.mean(axis=1) - vertices.mean(axis=0)) > 0)


def test_alpha_singular_facets_are_two_sided_by_default():
    vertices, faces = run_alpha(smoothing_radius=0.1, alpha_radius=0.75)
    assert Counter(face_keys(faces)) == {(0, 1, 2): 2, (0, 1, 3): 2, (0, 2, 3): 2}
    tri = vertices[faces]
    normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    for face in set(face_keys(faces)):
        matched = [n for k, n in zip(face_keys(faces), normals) if k == face]
        np.testing.assert_array_equal(matched[0], -matched[1])


def test_manifold_alpha_removes_two_sided_coincidence():
    _, faces = run_alpha(smoothing_radius=0.1, alpha_radius=0.75, force_manifold=True)
    keys = face_keys(faces)
    assert set(keys) == {(0, 1, 2), (0, 1, 3), (0, 2, 3)}
    assert len(keys) == len(set(keys))
    directed = Counter((a, b) for face in faces for a, b in zip(face, np.roll(face, -1)))
    assert all(count == 1 for count in directed.values())


def test_alpha_radius_defaults_to_smoothing_radius():
    v1, f1 = run_alpha(smoothing_radius=0.75)
    v2, f2 = run_alpha(smoothing_radius=0.75, alpha_radius=0.75)
    np.testing.assert_array_equal(v1, v2)
    assert Counter(face_keys(f1)) == Counter(face_keys(f2))


def test_two_disconnected_alpha_components_keep_source_rows():
    points = np.vstack((TETRA, TETRA + [10, 0, 0]))
    vertices, faces = run_alpha(points, smoothing_radius=0.1, alpha_radius=0.9)
    np.testing.assert_array_equal(vertices, points)
    assert len(faces) == 8
    assert sum(np.all(faces < 4, axis=1)) == sum(np.all(faces >= 4, axis=1)) == 4


def test_empty_alpha_surface_is_explicit_failure():
    with pytest.raises(RuntimeError, match="no triangles"):
        run_alpha(smoothing_radius=0.05, alpha_radius=0.05)


def test_alpha_shape_rejects_coplanar_input():
    square = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]])
    with pytest.raises(ValueError, match="non-coplanar input"):
        run_alpha(square)


@pytest.mark.parametrize("kwargs", [
    {"mesher": "wrong"},
    {"alpha_radius": 0.9},
    {"force_manifold": True},
    {"mesher": "alpha_shape", "max_edge_length": 1.0},
    {"mesher": "alpha_shape", "beta": 0.42},
    {"mesher": "alpha_shape", "radius_ratio_bound": 3.0},
    {"mesher": "alpha_shape", "alpha_radius": 0.0},
    {"mesher": "alpha_shape", "alpha_radius": np.inf},
    {"mesher": "alpha_shape", "alpha_radius": 1e-250},
    {"mesher": "alpha_shape", "force_manifold": "true"},
])
def test_mismatched_or_invalid_alpha_options(kwargs):
    with pytest.raises((TypeError, ValueError)):
        scale_space_surface_reconstruction(TETRA, **kwargs)


def test_shell_offsets_cover_both_components():
    points=np.vstack((TETRA,TETRA+[10,0,0]))
    v,faces,offsets,garbage=run_alpha(points,smoothing_radius=.1,alpha_radius=.9,return_shells=True)
    np.testing.assert_array_equal(v,points)
    np.testing.assert_array_equal(offsets,[0,4,8])
    assert offsets.dtype==np.int32 and garbage.shape==(0,3)
    assert {tuple(np.unique(faces[a:b])) for a,b in zip(offsets[:-1],offsets[1:])}=={
        (0,1,2,3),(4,5,6,7),
    }


def test_manifold_singular_mirrors_are_not_discarded():
    _,faces,offsets,garbage=run_alpha(smoothing_radius=.1,alpha_radius=.75,force_manifold=True,
                                    return_shells=True,border_angle=45.)
    assert len(faces)==3 and garbage.shape==(0,3)
    assert offsets[0]==0 and offsets[-1]==len(faces)


def test_manifold_diagnostics_report_discarded_faces():
    bubble=np.array([[3.,0.,0.],[4.,0.,.125],[4.,1.,0.],[3.,1.,.125]])
    points=np.vstack((TETRA,bubble))
    _,faces,offsets,garbage=run_alpha(points,smoothing_radius=.1,alpha_radius=.9,force_manifold=True,
                                    return_shells=True,border_angle=45.)
    assert offsets[0]==0 and offsets[-1]==len(faces) and np.all(np.diff(offsets)>=0)
    assert garbage.dtype==np.int32 and garbage.shape[1]==3 and len(garbage)>0
    assert garbage.min()>=0 and garbage.max()<len(points)
    assert np.all(np.logical_or((garbage<4).all(axis=1),(garbage>=4).all(axis=1)))
    assert (garbage>=4).all(axis=1).sum()==2
    combined=np.vstack((faces,garbage))
    expected={(0,1,2):1,(0,1,3):1,(0,2,3):1,(1,2,3):1}
    assert Counter(face_keys(combined[(combined>=4).all(axis=1)]-4))==expected


def test_shell_options_reject_incompatible_modes():
    with pytest.raises(ValueError,match="alpha_shape"):
        scale_space_surface_reconstruction(TETRA,return_shells=True)
    with pytest.raises(ValueError,match="force_manifold"):
        run_alpha(border_angle=45.)
    with pytest.raises(ValueError,match="border_angle"):
        run_alpha(force_manifold=True,border_angle=-1.)
