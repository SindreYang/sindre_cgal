"""CGAL 原生测量的解析、索引保持与非法输入合同。"""

import numpy as np
import pytest

from sindre_cgal.measure import get_boundary_length
from sindre_cgal.measure import get_discrete_vertex_curvatures
from sindre_cgal.measure import get_edge_lengths
from sindre_cgal.measure import get_face_areas
from sindre_cgal.measure import get_face_aspect_ratios
from sindre_cgal.measure import get_longest_boundary
from sindre_cgal.measure import get_matching_faces
from sindre_cgal.measure import get_mesh_normals
from sindre_cgal.measure import get_vertex_angle_sums


_RIGHT = (
    np.array([[0., 0., 0.], [3., 0., 0.], [0., 4., 0.]]),
    np.array([[0, 1, 2]], dtype=np.int32),
)


def _octahedron():
    vertices = np.array([[1., 0., 0.], [0., 1., 0.], [-1., 0., 0.],
                         [0., -1., 0.], [0., 0., 1.], [0., 0., -1.]])
    faces = [[p, a, b] for i in range(4) for p, a, b in ((4, i, (i + 1) % 4), (5, (i + 1) % 4, i))]
    return vertices, np.asarray(faces, dtype=np.int32)


def test_lengths_face_area_and_aspect_use_native_measurements_in_requested_order():
    edges = [[1, 2], [2, 0], [1, 0], [0, 1]]
    np.testing.assert_allclose(get_edge_lengths(_RIGHT, edges), [5., 4., 3., 3.])
    np.testing.assert_allclose(get_edge_lengths(_RIGHT, edges, squared=True), [25., 16., 9., 9.])
    np.testing.assert_allclose(get_face_areas(_RIGHT), [6.])
    np.testing.assert_allclose(get_face_areas(_RIGHT, squared=True), [36.])
    np.testing.assert_allclose(get_face_aspect_ratios(_RIGHT), [25./12.])
    assert get_edge_lengths(_RIGHT, []).shape == (0,)


def test_squared_metrics_do_not_round_the_root_before_resquaring():
    mesh = (np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 1.]]),
            np.array([[0, 1, 2]], dtype=np.int32))
    np.testing.assert_array_equal(get_edge_lengths(mesh, [[0, 2]], squared=True), [2.])
    np.testing.assert_array_equal(get_face_areas(mesh, squared=True), [.5])
    assert np.square(get_edge_lengths(mesh, [[0, 2]])[0]) != 2.
    assert np.square(get_face_areas(mesh)[0]) != .5


def test_boundary_lengths_preserve_native_representative_edge_and_closed_contract():
    v, _ = _RIGHT
    mesh = (np.vstack((v * .25 + [9., 0., 0.], v)), [[0, 1, 2], [3, 4, 5]])
    assert get_boundary_length(mesh, [0, 2]) == pytest.approx(3.)
    assert get_boundary_length(mesh, [2, 0]) == pytest.approx(3.)
    assert get_boundary_length(mesh, [4, 3]) == pytest.approx(12.)
    length, representative = get_longest_boundary(mesh)
    assert length == pytest.approx(12.)
    assert set(representative).issubset({3, 4, 5})
    assert get_boundary_length(mesh, representative) == pytest.approx(length)
    assert get_longest_boundary(_octahedron()) == (0., None)
    with pytest.raises(ValueError, match="not on a boundary"):
        get_boundary_length(_octahedron(), [0, 1])


def test_matching_uses_original_rows_position_rotation_and_winding():
    v, _ = _RIGHT
    shifted = v + [7., 0., 0.]
    a = (np.vstack((v, shifted)), [[0, 1, 2], [3, 4, 5]])
    b = (np.vstack((shifted, v[[1, 2, 0]])), [[0, 2, 1], [3, 4, 5]])
    common, left, right = get_matching_faces(a, b)
    np.testing.assert_array_equal(common, [[0, 1]])
    np.testing.assert_array_equal(left, [1])
    np.testing.assert_array_equal(right, [0])
    empty, unmatched, none = get_matching_faces(a, (np.empty((0, 3)), []))
    assert empty.shape == (0, 2) and len(none) == 0
    np.testing.assert_array_equal(unmatched, [0, 1])
    with pytest.raises(ValueError, match="repeated same-orientation"):
        get_matching_faces((np.vstack((v, v)), [[0, 1, 2], [3, 4, 5]]), a)


def test_octahedron_native_curvature_exact_symmetry_and_scaling():
    v, f = _octahedron()
    np.testing.assert_allclose(get_vertex_angle_sums((v, f)), 240., atol=1e-10)
    np.testing.assert_allclose(get_discrete_vertex_curvatures((v, f)), np.pi / np.sqrt(3), rtol=1e-12)
    np.testing.assert_allclose(get_discrete_vertex_curvatures((v, f), method="mean"), 1., rtol=1e-12)
    v2 = v * 4. + [5., 7., -3.]
    np.testing.assert_allclose(get_discrete_vertex_curvatures((v2, f)), np.pi / np.sqrt(3) / 16., rtol=1e-12)
    np.testing.assert_allclose(get_discrete_vertex_curvatures((v2, f), method="mean"), .25, rtol=1e-12)


def test_boundary_angle_and_explicit_undefined_curvature():
    v, f = _RIGHT
    mesh = (np.vstack((v, [8., 0., 0.])), f)
    assert get_vertex_angle_sums(mesh)[[0, 3]].tolist() == pytest.approx([90., 0.])
    assert get_vertex_angle_sums(mesh).sum() == pytest.approx(180.)
    for method in ("gaussian", "mean"):
        assert np.isnan(get_discrete_vertex_curvatures(mesh, method=method)).all()


def test_open_saddle_interior_has_negative_gaussian_and_zero_mean_curvature():
    # 每个中心角都是 120°；每个钝角三角形对中心的混合面积是三角面积的一半。
    v = np.array([[1., 0., 1.], [0., 1., -1.], [0., 0., 0.],
                  [-1., 0., 1.], [0., -1., -1.], [9., 9., 9.]])
    f = np.array([[2, 3, 4], [2, 0, 1], [2, 4, 0], [2, 1, 3]])
    angles = get_vertex_angle_sums((v, f))
    gaussian = get_discrete_vertex_curvatures((v, f))
    mean = get_discrete_vertex_curvatures((v, f), method="mean")
    assert angles[2] == pytest.approx(480.) and angles[5] == 0.
    assert gaussian[2] == pytest.approx(-2. * np.pi / (3. * np.sqrt(3.)), rel=1e-12)
    assert mean[2] == pytest.approx(0., abs=1e-12)
    assert np.isnan(gaussian[[0, 1, 3, 4, 5]]).all()
    assert np.isnan(mean[[0, 1, 3, 4, 5]]).all()


def test_polygon_normals_keep_rows_and_winding_without_triangulation():
    v = np.array([[0., 0., 0.], [2., 0., 0.], [2., 1., 0.], [0., 1., 0.],
                  [5., 0., 0.], [6., 0., 0.], [5., 1., 0.]])
    f = [[0, 1, 2, 3], [6, 5, 4]]
    fn, vn = get_mesh_normals((v, f), polygons=True)
    np.testing.assert_allclose(fn, [[0., 0., 1.], [0., 0., -1.]])
    np.testing.assert_allclose(vn[:4], np.tile(fn[0], (4, 1)))
    np.testing.assert_allclose(vn[4:], np.tile(fn[1], (3, 1)))
    with pytest.raises(ValueError, match="simple"):
        get_mesh_normals((v, [[0, 2, 1, 3]]), polygons=True)
    nonplanar = v.copy()
    nonplanar[3, 2] = .1
    with pytest.raises(ValueError, match="planar"):
        get_mesh_normals((nonplanar, f), polygons=True)


def test_concave_polygon_and_neighboring_triangle_keep_their_source_normals():
    v = np.array([[0., 0., 0.], [3., 0., 0.], [3., 2., 0.], [1., 1., 0.],
                  [0., 2., 0.], [0., 0., 2.]])
    faces = [[1, 0, 5], [0, 1, 2, 3, 4]]
    fn, vn = get_mesh_normals((v, faces), polygons=True)
    np.testing.assert_allclose(fn, [[0., 1., 0.], [0., 0., 1.]])
    np.testing.assert_allclose(vn[[2, 3, 4]], np.tile(fn[1], (3, 1)))
    np.testing.assert_allclose(vn[5], fn[0])
    np.testing.assert_allclose(vn[[0, 1], 0], 0.)
    assert np.all(vn[[0, 1], 1:] > 0.)
    np.testing.assert_allclose(np.linalg.norm(vn[[0, 1]], axis=1), 1.)


@pytest.mark.parametrize("edges", [[[0, 3]], [[False, True]], [[0, 1 << 32]], [[0, -1]], [[0, 0]]])
def test_edge_query_rejects_unsafe_indices(edges):
    with pytest.raises(ValueError, match="Edge|edge"):
        get_edge_lengths(_RIGHT, edges)
