"""三角面空间查询的 Python 入口回归。"""
import numpy as np
import pytest

from sindre_cgal.spatial import SegmentAABBTree2, TriangleAABBTree


def test_closest_points_keep_original_face_ids():
    vertices = np.array([[0., 0, 0], [1., 0, 0], [0., 1, 0], [0., 0, 2], [1., 0, 2], [0., 1, 2]])
    tree = TriangleAABBTree(vertices, [[3, 4, 5], [0, 1, 2]])
    vertices[:] = 20.
    closest, faces, distances = tree.get_closest_points([[0.25, 0.25, -1.], [0.25, 0.25, 2.5]])
    np.testing.assert_allclose(closest, [[0.25, 0.25, 0.], [0.25, 0.25, 2.]])
    np.testing.assert_array_equal(faces, [1, 0])
    np.testing.assert_allclose(distances, [1., 0.25])
    assert tree.get_closest_points(np.empty((0, 3)))[0].shape == (0, 3)


def test_segments_report_all_original_face_ids():
    vertices = [[0., 0, 0], [1., 0, 0], [0., 1, 0], [0., 0, 2], [1., 0, 2], [0., 1, 2]]
    tree = TriangleAABBTree(vertices, [[3, 4, 5], [0, 1, 2]])
    start = [[0.1, 0.1, -1.], [2., 2., -1.], [0., 0., 0.]]
    end = [[0.1, 0.1, 3.], [2., 2., 3.], [0., 0., -1.]]
    assert tree.get_segment_intersections(start, end) == [[0, 1], [], [1]]


def test_invalid_geometry_and_queries():
    with pytest.raises(ValueError, match="at least one triangle"):
        TriangleAABBTree(np.eye(3), np.empty((0, 3), dtype=np.int32))
    with pytest.raises(ValueError, match="degenerate"):
        TriangleAABBTree(np.zeros((3, 3)), [[0, 1, 2]])
    tree = TriangleAABBTree(np.eye(3), [[0, 1, 2]])
    with pytest.raises(ValueError, match="finite"):
        tree.get_closest_points([[0., np.inf, 0.]])
    with pytest.raises(ValueError, match="matching"):
        tree.get_segment_intersections(np.eye(3), [[0., 0., 0.]])
    with pytest.raises(ValueError, match="must differ"):
        tree.get_segment_intersections(np.eye(3), np.eye(3))


def test_first_ray_hit_is_nearest_forward_face_beyond_through_point():
    """近面故意放在面索引 1，区分几何最近与遍历顺序。"""
    vertices = [[0, 0, 2], [1, 0, 2], [0, 1, 2], [0, 0, 0], [1, 0, 0], [0, 1, 0]]
    tree = TriangleAABBTree(vertices, [[0, 1, 2], [3, 4, 5]])
    origins = [[0.25, 0.25, -1], [0.25, 0.25, -1], [0.25, 0.25, 0]]
    through = [[0.25, 0.25, -0.5], [0.25, 0.25, -2], [0.25, 0.25, 1]]
    hits = tree.get_first_ray_intersections(origins, through)
    assert hits[1] is None
    for hit in (hits[0], hits[2]):
        assert hit[0] == 1
        np.testing.assert_allclose(hit[1], [[0.25, 0.25, 0]])


def test_first_ray_hit_retains_coplanar_overlap_and_orders_its_endpoints():
    """共面交线保留完整重合线段，反转射线会改变端点次序。"""
    tree = TriangleAABBTree([[0, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 1, 2]])
    origins = [[-1, 0.25, 0], [2, 0.25, 0], [0.25, 0.25, 0]]
    through = [[0, 0.25, 0], [1, 0.25, 0], [1, 0.25, 0]]
    hits = tree.get_first_ray_intersections(origins, through)
    for hit in hits:
        assert hit[0] == 0
    np.testing.assert_allclose(hits[0][1], [[0, 0.25, 0], [0.75, 0.25, 0]])
    np.testing.assert_allclose(hits[1][1], [[0.75, 0.25, 0], [0, 0.25, 0]])
    np.testing.assert_allclose(hits[2][1], [[0.25, 0.25, 0], [0.75, 0.25, 0]])


def test_first_ray_hit_checks_matching_finite_nondegenerate_queries():
    """批量射线拒绝错行、非有限值与零方向；空批次合法。"""
    tree = TriangleAABBTree([[0, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 1, 2]])
    with pytest.raises(ValueError, match="matching lengths"):
        tree.get_first_ray_intersections([[0, 0, 0]], np.empty((0, 3)))
    with pytest.raises(ValueError, match="nonzero"):
        tree.get_first_ray_intersections([[0, 0, 0]], [[0, 0, 0]])
    with pytest.raises(ValueError, match="finite"):
        tree.get_first_ray_intersections([[0, 0, 0]], [[np.inf, 0, 0]])
    assert tree.get_first_ray_intersections(np.empty((0, 3)), np.empty((0, 3))) == []


def test_first_ray_hit_skips_by_original_face_rows_for_the_entire_batch():
    vertices = [[0, 0, 2], [1, 0, 2], [0, 1, 2], [0, 0, 0], [1, 0, 0], [0, 1, 0]]
    tree = TriangleAABBTree(vertices, [[0, 1, 2], [3, 4, 5]])
    origins = [[0.25, 0.25, -1], [0.25, 0.25, 3], [2, 2, -1]]
    through = [[0.25, 0.25, 0], [0.25, 0.25, 2], [2, 2, 0]]
    assert [h[0] if h is not None else None for h in tree.get_first_ray_intersections(origins, through)] == [1, 0, None]
    assert [h[0] if h is not None else None for h in tree.get_first_ray_intersections(origins, through, skip_face_indices=[])] == [1, 0, None]

    hits = tree.get_first_ray_intersections(origins, through, skip_face_indices=np.array([1, 1]))
    assert hits[2] is None
    for face, xyz in hits[:2]:
        assert face == 0
        np.testing.assert_array_equal(xyz, [[0.25, 0.25, 2]])

    assert tree.get_first_ray_intersections(origins, through, skip_face_indices=[0, 1]) == [None, None, None]
    assert [h[0] if h is not None else None for h in tree.get_first_ray_intersections(origins, through)] == [1, 0, None]


@pytest.mark.parametrize(
    ("indices", "error"),
    [
        ([-1], ValueError),
        ([1], ValueError),
        ([2**63], ValueError),
        ([0.0], TypeError),
        ([True], TypeError),
        ([np.bool_(False)], TypeError),
        ("", TypeError),
        (np.empty((0, 1), dtype=int), ValueError),
        (np.array(0), ValueError),
    ],
)
def test_first_ray_hit_rejects_invalid_skip_rows_even_on_empty_batch(indices, error):
    tree = TriangleAABBTree([[0, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 1, 2]])
    empty = np.empty((0, 3))
    with pytest.raises(error):
        tree.get_first_ray_intersections(empty, empty, skip_face_indices=indices)


@pytest.mark.parametrize("return_geometry", [False, True])
def test_any_ray_intersections_uses_original_face_ids(return_geometry):
    vertices = [[0, 0, 2], [1, 0, 2], [0, 1, 2], [0, 0, 0], [1, 0, 0], [0, 1, 0]]
    tree = TriangleAABBTree(vertices, [[0, 1, 2], [3, 4, 5]])
    hits = tree.get_any_ray_intersections(
        [[0.25, 0.25, -1], [2, 2, -1]], [[0.25, 0.25, 0], [2, 2, 0]], return_geometry=return_geometry,
    )
    assert hits[1] is None
    if return_geometry:
        face, points = hits[0]
        assert face in {0, 1}
        np.testing.assert_array_equal(points, [[0.25, 0.25, 2 if face == 0 else 0]])
    else:
        assert hits[0] in {0, 1}
    assert tree.get_any_ray_intersections(np.empty((0, 3)), np.empty((0, 3)), return_geometry=return_geometry) == []
    with pytest.raises(ValueError, match="nonzero"):
        tree.get_any_ray_intersections([[0, 0, 0]], [[0, 0, 0]], return_geometry=return_geometry)


def test_segment_intersection_geometry_preserves_face_order_and_finite_endpoints():
    vertices = [[0, 0, 1], [2, 0, 1], [0, 2, 1], [0, 0, 0], [2, 0, 0], [0, 2, 0]]
    tree = TriangleAABBTree(vertices, [[0, 1, 2], [3, 4, 5]])
    start = [[0.25, 0.25, -1], [2, 0.5, 0], [0.25, 0.25, -2]]
    end = [[0.25, 0.25, 1], [-1, 0.5, 0], [0.25, 0.25, -1]]
    hits = tree.get_segment_intersections(start, end, return_geometry=True)
    assert [[idx for idx, _ in row] for row in hits] == tree.get_segment_intersections(start, end)
    assert [idx for idx, _ in hits[0]] == [0, 1]
    np.testing.assert_array_equal(hits[0][0][1], [[0.25, 0.25, 1]])
    np.testing.assert_array_equal(hits[0][1][1], [[0.25, 0.25, 0]])
    assert hits[1][0][0] == 1
    np.testing.assert_array_equal(hits[1][0][1], [[1.5, 0.5, 0], [0, 0.5, 0]])
    assert hits[2] == []
    assert tree.get_segment_intersections(np.empty((0, 3)), np.empty((0, 3)), return_geometry=True) == []


def test_segment_intersection_geometry_rejects_invalid_options():
    tree = TriangleAABBTree([[0, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 1, 2]])
    with pytest.raises(TypeError, match="return_geometry"):
        tree.get_segment_intersections([], [], return_geometry=1)
    with pytest.raises(ValueError, match="must differ"):
        tree.get_segment_intersections([[0, 0, 0]], [[0, 0, 0]], return_geometry=True)


def test_all_rays_keep_duplicate_faces_and_extend_beyond_through():
    vertices = [[0, 0, 2], [2, 0, 2], [0, 2, 2], [0, 0, 0], [2, 0, 0], [0, 2, 0]]
    tree = TriangleAABBTree(vertices, [[0, 1, 2], [3, 4, 5], [0, 1, 2]])
    hits = tree.get_all_ray_intersections(
        [[0.25, 0.25, 0], [-1, 0.5, 0], [0.25, 0.25, 0.5]],
        [[0.25, 0.25, 1], [-0.5, 0.5, 0], [0.25, 0.25, 1]],
    )
    assert [[face for face, _ in batch] for batch in hits] == [[0, 1, 2], [1], [0, 2]]
    for face, xyz in hits[0]:
        np.testing.assert_array_equal(xyz, [[0.25, 0.25, 0 if face == 1 else 2]])
    np.testing.assert_array_equal(hits[1][0][1], [[0, 0.5, 0], [1.5, 0.5, 0]])
    assert tree.get_all_ray_intersections([[0.25, 0.25, 3]], [[0.25, 0.25, 4]]) == [[]]
    empty = np.empty((0, 3))
    assert tree.get_all_ray_intersections(empty, empty) == []
    with pytest.raises(ValueError, match="nonzero"):
        tree.get_all_ray_intersections([[0, 0, 0]], [[0, 0, 0]])
    with pytest.raises(ValueError, match="matching"):
        tree.get_all_ray_intersections(empty, [[0, 0, 0]])


def test_2d_segment_index_keeps_ids_and_finite_contact():
    start = np.array([[0., 0.], [3., 0.], [0., 0.], [0., -1.]])
    end = np.array([[2., 0.], [3., 1.], [2., 0.], [0., 0.]])
    tree = SegmentAABBTree2(start, end)
    start[:] = 50
    assert tree.get_segment_intersections(
        [[1., -1.], [1., 0.], [-1., 0.], [1., 2.]],
        [[1., 1.], [2.5, 0.], [0., 0.], [2., 2.]],
    ) == [[0, 2], [0, 2], [0, 2, 3], []]
    assert tree.get_segment_intersections(np.empty((0, 2)), np.empty((0, 2))) == []


def test_2d_segment_index_rejects_invalid_endpoints():
    with pytest.raises(ValueError, match="at least one"):
        SegmentAABBTree2(np.empty((0, 2)), np.empty((0, 2)))
    with pytest.raises(ValueError, match="must differ"):
        SegmentAABBTree2([[0., 0.]], [[0., 0.]])
    tree = SegmentAABBTree2([[0., 0.]], [[1., 0.]])
    with pytest.raises(ValueError, match="matching finite"):
        tree.get_segment_intersections([[0., 0.]], [[float("nan"), 1.]])
    with pytest.raises(ValueError, match="must differ"):
        tree.get_segment_intersections([[0., 0.]], [[0., 0.]])
