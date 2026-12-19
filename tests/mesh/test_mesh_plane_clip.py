"""裁剪面、实体截口与非法输入验证。"""
from collections import Counter

import numpy as np
import pytest

from sindre_cgal.mesh_clipping import clip_mesh_plane
from sindre_cgal.mesh_clipping import refine_mesh_plane

V = np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]],dtype=float)
F = np.array([[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],
              [1,2,6],[1,6,5],[2,3,7],[2,7,6],[3,0,4],[3,4,7]],dtype=np.int32)


def edge_counts(f):
    return Counter(tuple(sorted((i,j))) for a,b,c in f for i,j in ((a,b),(b,c),(c,a)))


@pytest.mark.parametrize("keep,expected", [("negative",0.25),("positive",0.75)])
def test_closed_cube_cap_volume(keep,expected):
    v,f=clip_mesh_plane((V,F),[1,0,0,-.25],keep=keep,cap=True)
    assert set(edge_counts(f).values())=={2}
    assert np.linalg.det(v[f]).sum()/6 == pytest.approx(expected)
    assert len(np.unique(f))==len(v)
    assert ((v[:,0]<=.25) if keep=="negative" else (v[:,0]>=.25)).all()


def test_open_cut_triangle_with_boundary():
    v,f=clip_mesh_plane((V[:4],[[0,1,2]]),[1,0,0,-.25])
    assert v.shape==(3,3) and f.shape==(1,3)
    assert set(edge_counts(f).values())=={1}
    assert v[:,0].max()==.25


def test_masking_entire_clip():
    v,f=clip_mesh_plane((V,F),[1,0,0,1])
    assert v.shape==(0,3) and f.shape==(0,3)
    v,f=clip_mesh_plane((V,F),[1,0,0,-2],cap=True)
    assert np.linalg.det(v[f]).sum()/6 == pytest.approx(1.0)


def test_rejects_open_cap_or_bad_inputs():
    with pytest.raises(ValueError,match="closed"):
        clip_mesh_plane((V,F[:-1]),[1,0,0,-.25],cap=True)
    with pytest.raises(ValueError,match="normal"):
        clip_mesh_plane((V,F),[0,0,0,1])
    with pytest.raises(ValueError):
        clip_mesh_plane((V,F.astype(float)),[1,0,0,0])


def test_rejects_global_self_intersection():
    p=np.array([[0,0,0],[3,0,0],[0,3,0],[1,1,-1],[1,1,1],[2,1,0]])
    with pytest.raises(ValueError,match="self-intersections"):
        clip_mesh_plane((p,[[0,1,2],[3,4,5]]),[0,0,1,0])


def test_refine_closed_cube_retains_both_sides_and_volume():
    v, f = refine_mesh_plane((V, F), [1, 0, 0, -.25])
    assert v.dtype == np.float64 and f.dtype == np.int32
    assert len(f) > len(F)
    assert (v[:, 0] < .25).any() and (v[:, 0] > .25).any()
    assert not ((v[f, 0].min(axis=1) < .25) & (v[f, 0].max(axis=1) > .25)).any()
    assert set(edge_counts(f).values()) == {2}
    assert np.linalg.det(v[f]).sum() / 6 == pytest.approx(1.0)
    assert len(v) == len(np.unique(v, axis=0))


def test_refine_open_square_keeps_one_connected_seam():
    vertices = V[:4].copy()
    faces = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int32)
    v, f = refine_mesh_plane((vertices, faces), [1, 0, 0, -.25])
    counts = edge_counts(f)
    seam_counts = [cnt for edge, cnt in counts.items() if (v[list(edge), 0] == .25).all()]
    assert seam_counts == [2, 2]
    areas = np.cross(v[f[:, 1]] - v[f[:, 0]], v[f[:, 2]] - v[f[:, 0]])[:, 2] / 2
    assert (areas > 0).all() and np.sum(areas) == pytest.approx(1.0)
    np.testing.assert_array_equal(vertices, V[:4])
    np.testing.assert_array_equal(faces, [[0, 1, 2], [0, 2, 3]])


@pytest.mark.parametrize("plane", [[0, 0, 1, 0], [1, 0, 0, -2]])
def test_refine_coplanar_or_miss_is_equivalent_to_input(plane):
    faces = [[0, 1, 2], [0, 2, 3]]
    v, f = refine_mesh_plane((V[:4], faces), plane)
    np.testing.assert_array_equal(v, V[:4])
    assert {tuple(sorted(face)) for face in f} == {tuple(face) for face in faces}


def test_refine_rejects_self_intersection_and_silent_dropped_faces():
    p = np.array([[0, 0, 0], [3, 0, 0], [0, 3, 0], [1, 1, -1], [1, 1, 1], [2, 1, 0]])
    with pytest.raises(ValueError, match="self-intersections"):
        refine_mesh_plane((p, [[0, 1, 2], [3, 4, 5]]), [0, 0, 1, 0])
    with pytest.raises(ValueError, match="triangle insertion rejected"):
        refine_mesh_plane((V[:4], [[0, 1, 2], [0, 1, 2]]), [1, 0, 0, -.25])
    with pytest.raises(ValueError, match="nonzero normal"):
        refine_mesh_plane((V[:4], [[0, 1, 2]]), [0, 0, 0, 1])


@pytest.mark.parametrize("keep", ["negative", "positive"])
def test_cgal_coplanar_triangle_default_and_exclusion(keep):
    """复现 CGAL 6.2.1 的完整共面三角形用例，两个保留侧均适用。"""
    points = np.array([[0, 0, 0], [0, 4, 0], [4, 0, 0]], dtype=float)
    mesh = points, [[0, 1, 2]]
    plane = [0, 0, 1, 0]
    default_v, default_f = clip_mesh_plane(mesh, plane, keep=keep)
    compact_v, compact_f = clip_mesh_plane(mesh, plane, keep=keep, keep_coplanar=True)
    np.testing.assert_array_equal(default_v, compact_v)
    np.testing.assert_array_equal(default_f, compact_f)
    assert compact_f.shape == (1, 3)
    assert set(map(tuple, compact_v[compact_f[0]])) == set(map(tuple, points))

    v, f = clip_mesh_plane(mesh, plane, keep=keep, keep_coplanar=False)
    assert v.shape == f.shape == (0, 3)


@pytest.mark.parametrize("keep,sign", [("negative", -1), ("positive", 1)])
def test_noncompact_clip_preserves_strictly_retained_face(keep, sign):
    """丢弃共面三角形不影响保留侧三角形，也不引入封口。"""
    triangle = np.array([[0, 0, 0], [0, 4, 0], [4, 0, 0]], dtype=float)
    points = np.vstack((triangle, triangle + [0, 0, sign], triangle - [0, 0, sign]))
    mesh = points, np.arange(9).reshape(3, 3)
    _, compact_f = clip_mesh_plane(mesh, [0, 0, 1, 0], keep=keep)
    v, f = clip_mesh_plane(mesh, [0, 0, 1, 0], keep=keep, keep_coplanar=False)
    assert compact_f.shape == (2, 3)
    assert v.shape == (3, 3) and f.shape == (1, 3)
    assert (v[:, 2] == sign).all()
    assert set(edge_counts(f).values()) == {1}


def test_noncompact_clip_rejects_cap_even_for_empty_input():
    """不允许 CGAL 静默覆盖实体封口的共面选项。"""
    for mesh in ((V, F), (np.empty((0, 3)), np.empty((0, 3), dtype=np.int32))):
        with pytest.raises(ValueError, match="requires cap=False"):
            clip_mesh_plane(mesh, [1, 0, 0, 0], cap=True, keep_coplanar=False)


@pytest.mark.parametrize("keep,expected_area", [("negative", .25), ("positive", .75)])
def test_clip_and_refinement_agree_on_retained_open_square_area(keep, expected_area):
    vertices = V[:4]
    faces = [[0, 1, 2], [0, 2, 3]]
    plane = [1, 0, 0, -.25]
    refined = refine_mesh_plane((vertices, faces), plane)
    for mesh in ((vertices, faces), refined):
        v, f = clip_mesh_plane(mesh, plane, keep=keep, keep_coplanar=False)
        a, b, c = v[f].transpose(1, 0, 2)
        areas = np.cross(b - a, c - a)[:, 2] / 2
        assert (areas > 0).all()
        assert areas.sum() == pytest.approx(expected_area)
