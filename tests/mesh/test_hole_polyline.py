"""无承载网格的有序边界补片：拓扑、绕序、输入和搜索失败。"""

import numpy as np
import pytest

from sindre_cgal.mesh_hole_filling import triangulate_hole_polyline


def check_disk(points, faces):
    n = len(points)
    assert faces.shape == (n - 2, 3) and faces.dtype == np.int32
    assert faces.min() == 0 and faces.max() == n - 1
    directed = np.concatenate((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]))
    edges = {tuple(edge) for edge in directed}
    assert len(edges) == len(directed)
    expected = {(i, (i + 1) % n) for i in range(n)}
    assert {(a, b) for a, b in edges if (b, a) not in edges} == expected
    assert np.all(np.linalg.norm(np.cross(points[faces[:, 1]] - points[faces[:, 0]],
                                           points[faces[:, 2]] - points[faces[:, 0]]), axis=1) > 0)


def test_concave_planar_disk_matches_area_and_input_winding():
    points = np.array([[0, 0, 0], [3, 0, 0], [3, 3, 0], [2, 3, 0],
                       [2, 1, 0], [1, 1, 0], [1, 3, 0], [0, 3, 0]])
    for ring, sign in [(points, 1), (points[::-1], -1)]:
        snapshot = ring.copy()
        faces = triangulate_hole_polyline(ring)
        check_disk(ring, faces)
        np.testing.assert_array_equal(ring, snapshot)
        xyz = ring[faces]
        twice_area = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0])[:, 2]
        assert np.all(sign * twice_area > 0)
        assert twice_area.sum() == sign * 14
        np.testing.assert_array_equal(faces, triangulate_hole_polyline(np.vstack((ring, ring[0]))))


def test_official_nonplanar_quad_3d_delaunay():
    # CGAL v6.2.1 PMP_Mesh_repair/test/PMP_Mesh_repair/data-repair/quad.polylines.txt
    points = np.array([
        [-0.07132320590672242, -0.26783080147668059, 0.26783080147668059],
        [-0.019741677460556138, 0.25493541936513903, 0.25493541936513903],
        [0.062419314644788872, 0.23439517133880278, -0.23439517133880278],
        [0.018991816816589863, -0.24525204579585252, -0.24525204579585252],
    ])
    check_disk(points, triangulate_hole_polyline(points, prefer_planar=False))


def test_single_triangle():
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]])
    check_disk(points, triangulate_hole_polyline(points))


@pytest.mark.parametrize("points, message", [
    ([[0, 0], [1, 1], [0, 1]], "finite real"),
    ([[0, 0, 0], [1, 1, 0], [0, 0, 0]], "3 to 1024"),
    ([[0, 0, 0], [1, 1, 0], [2, 2, 0]], "collinear"),
    ([[0, 0, 0], [1, 1, 0], [0, 1, 0], [1, 0, 0]], "self-intersect"),
    ([[0, 0, 0], [2, 0, 0], [1, 0, 0], [1, 1, 0]], "overlap"),
    ([[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 0, 0], [0, 1, 0]], "distinct"),
    ([[0, 0, 0], [1, 1, 0], [0, 1, np.inf]], "finite"),
    (np.empty((0, 3)), "3 to 1024"),
])
def test_invalid_boundary(points, message):
    with pytest.raises(ValueError, match=message):
        triangulate_hole_polyline(points)


def test_invalid_search_options_and_bounds():
    t = np.arange(257) * (2.0 * np.pi / 257)
    points = np.column_stack((np.cos(t), np.sin(t), np.zeros_like(t)))
    with pytest.raises(ValueError, match="at most 256"):
        triangulate_hole_polyline(points, allow_cubic=True)
    with pytest.raises(TypeError, match="booleans"):
        triangulate_hole_polyline(points, prefer_planar=1)
