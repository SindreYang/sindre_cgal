"""精确三维平面凸包的原始行映射、拓扑和输入合同。"""

from collections import Counter

import numpy as np
import pytest

from sindre_cgal.point_geometry import convex_hull_indices, coplanar_hull_indices


def test_oblique_hull_is_one_open_disk_with_original_corner_rows():
    # z=x+2y，带内部点、重复角点和边上的非极点。
    points = np.array([
        [1., 1., 3.], [2., 2., 6.], [0., 0., 0.], [2., 0., 2.],
        [0., 2., 4.], [2., 2., 6.], [1., 0., 1.],
    ])
    original = points.copy()
    faces = coplanar_hull_indices(points)
    assert faces.dtype == np.int32
    assert faces.shape == (2, 3)
    assert set(faces.flat) == {1, 2, 3, 4}
    assert len({tuple(sorted(face)) for face in faces}) == 2
    np.testing.assert_array_equal(points, original)

    directed = Counter((int(a), int(b)) for face in faces for a, b in zip(face, np.roll(face, -1)))
    edges = Counter({tuple(sorted((a, b))): directed[a, b] + directed[b, a] for a, b in directed})
    assert {edge for edge, count in edges.items() if count == 1} == {
        (1, 3), (1, 4), (2, 3), (2, 4),
    }
    assert sorted(edges.values()) == [1, 1, 1, 1, 2]
    assert all(directed[a, b] == directed[b, a] == 1 for a, b in edges if edges[a, b] == 2)
    assert len(set(faces.flat)) - len(edges) + len(faces) == 1

    triangles = points[faces]
    area_normals = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    assert np.dot(area_normals[0], area_normals[1]) > 0
    np.testing.assert_allclose(np.linalg.norm(area_normals, axis=1).sum() / 2, 4 * np.sqrt(6))


@pytest.mark.parametrize(("points", "source_rows"), [
    ([[1, 0, 0], [1, 1, 0], [1, 0, 1], [1, 1, 0]], {0, 1, 2}),
    ([[0, 1, 0], [1, 1, 0], [0, 1, 1], [0, 1, 1]], {0, 1, 2}),
    ([[0, 0, 4], [1, 0, 4], [0, 1, 4], [0, 0, 4]], {0, 1, 2}),
])
def test_projection_axis_fallbacks_and_duplicate_corner(points, source_rows):
    faces = coplanar_hull_indices(points)
    assert faces.shape == (1, 3)
    assert set(faces[0]) == source_rows


@pytest.mark.parametrize("points", [
    np.empty((0, 3)),
    [[1, 2, 3], [1, 2, 3]],
    [[0, 0, 0], [-1, -2, -3], [2, 4, 6]],
    [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
    [[0, 0, 2], [1, 0, 2], [0, 1, 2], [1, 1, np.nextafter(2., np.inf)]],
])
def test_other_affine_ranks_rejected_even_one_float_step_off_plane(points):
    with pytest.raises(ValueError, match="coplanar.*noncollinear"):
        coplanar_hull_indices(points)


@pytest.mark.parametrize(("points", "error"), [
    ([[0, 0], [1, 0], [0, 1]], "Nx3"),
    ([0, 0, 0], "Nx3"),
    ([[0, 0, np.nan], [1, 0, 0], [0, 1, 0]], "finite"),
    ([[0, 0, np.inf], [1, 0, 0], [0, 1, 0]], "finite"),
])
def test_invalid_input(points, error):
    with pytest.raises(ValueError, match=error):
        coplanar_hull_indices(points)


def test_old_volume_only_entry_is_unchanged():
    points = [[0, 0, 0], [1, 0, 0], [0, 1, 0]]
    assert coplanar_hull_indices(points).shape == (1, 3)
    with pytest.raises(ValueError, match="noncoplanar"):
        convex_hull_indices(points)
