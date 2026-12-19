"""三角面平面区域生长的原始编号与前置条件验收。"""
import numpy as np
import pytest

from sindre_cgal.shape_detection import detect_mesh_planes


def test_official_cube_sd_triangulated_in_original_face_groups():
    # 固定 CGAL 6.2.1 Data/data/meshes/cube-sd.off；每个原四边面拆为两三角。
    # 上游 test_region_growing_on_cube.cpp 对原四边面期待 6 个独立平面。
    ring = np.array([[1, 0], [0, 1], [-1, 0], [0, -1]], dtype=float)
    v = np.column_stack((np.vstack((ring, ring)), np.repeat([1.4142, 0.0], 4)))
    quads = np.array([[0, 1, 2, 3], [7, 4, 0, 3], [4, 5, 1, 0],
                      [5, 6, 2, 1], [3, 2, 6, 7], [6, 5, 4, 7]])
    f = np.array([q[[0, i, i + 1]] for q in quads for i in (1, 2)])
    order = np.array([5, 11, 4, 0, 8, 3, 2, 7, 10, 9, 1, 6])
    f = f[order]
    labels, planes = detect_mesh_planes((v, f), max_distance=0.1, max_angle=25)
    assert labels.shape == (12,)
    assert np.all(labels >= 0)
    assert planes.shape == (6, 4)
    assert len(np.unique(labels)) == 6
    assert np.all(np.bincount(labels) == 2)
    grouped = labels[np.argsort(order)].reshape(6, 2)
    assert np.all(grouped[:, 0] == grouped[:, 1])
    np.testing.assert_allclose(np.linalg.norm(planes[:, :3], axis=1), 1, atol=1e-12)
    residuals = np.einsum("ijk,ik->ij", v[f], planes[labels, :3]) + planes[labels, 3, None]
    np.testing.assert_allclose(residuals, 0.0, atol=1e-10)


def test_open_connected_faces_not_joined_to_disconnected_coplanar_face():
    v = np.array([[0, 0, 4], [1, 0, 4], [0, 1, 4], [1, 1, 4],
                  [2, 0, 4], [3, 0, 4], [2, 1, 4]], dtype=float)
    f = np.array([[1, 3, 2], [4, 5, 6], [0, 1, 2]])
    labels, planes = detect_mesh_planes((v, f), max_distance=1e-5, min_region_size=2)
    np.testing.assert_array_equal(labels, [0, -1, 0])
    assert planes.shape == (1, 4)
    np.testing.assert_allclose(v[f[0]] @ planes[0, :3] + planes[0, 3], 0, atol=1e-10)
    np.testing.assert_array_equal(f, [[1, 3, 2], [4, 5, 6], [0, 1, 2]])


def test_vertex_only_contact_is_not_an_edge_neighbor():
    v = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]]
    labels, planes = detect_mesh_planes((v, [[0, 1, 2], [0, 3, 4]]), max_distance=0.01)
    assert labels[0] != labels[1]
    assert planes.shape == (2, 4)


@pytest.mark.parametrize("faces", [[], [[0, 1, 2]]])
def test_no_eligible_region(faces):
    result, planes = detect_mesh_planes(
        ([[0, 0, 0], [1, 0, 0], [0, 1, 0]], faces), max_distance=0, min_region_size=2
    )
    np.testing.assert_array_equal(result, [-1] * len(faces))
    assert planes.shape == (0, 4)


@pytest.mark.parametrize(("faces", "match"), [
    ([[0, 1, 1]], "Degenerate"),
    ([[0, 1, 4]], "out of range"),
    ([[0, 1, 2], [0, 1, 2]], "topology"),
    ([[0, 1, 2], [0, 1, 3]], "topology"),
    ([[0.0, 1.0, 2.0]], "integer"),
    ([[0, 1, 2**32]], "out of range"),
])
def test_invalid_face_indices_and_topology(faces, match):
    with pytest.raises(ValueError, match=match):
        detect_mesh_planes(([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], faces), max_distance=0)


@pytest.mark.parametrize("kwargs", [
    {"max_distance": -1}, {"max_distance": np.inf}, {"max_distance": 1e200},
    {"max_angle": 90.01}, {"max_angle": np.nan},
    {"min_region_size": 0}, {"min_region_size": True}, {"min_region_size": 2.0},
])
def test_invalid_settings(kwargs):
    settings = {"max_distance": 0.01, **kwargs}
    with pytest.raises((ValueError, TypeError)):
        detect_mesh_planes(([[0, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 1, 2]]), **settings)
