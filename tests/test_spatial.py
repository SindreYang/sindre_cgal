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





def test_aabb_native_distance_seed_modes_keep_closest_result():
    v = np.asarray([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.],
                    [10., 0., 4.], [12., 0., 4.], [10., 2., 4.]])
    f = [[0, 1, 2], [3, 4, 5]]
    points = [[.3, .5, 1.], [10.4, .6, 2.5], [0., 2., 0.]]
    default = TriangleAABBTree(v, f).get_closest_points(points)
    np.testing.assert_allclose(default[0], [[.3, .5, 0.], [10.4, .6, 4.], [0., 2., 0.]])
    np.testing.assert_array_equal(default[1], [0, 1, 0])
    np.testing.assert_allclose(default[2], [1., 2.25, 0.])
    variants = [
        TriangleAABBTree(v, f, accelerate_distances=False).get_closest_points(points),
        TriangleAABBTree(v, f, distance_samples=[[1, 2], [1, 1]]).get_closest_points(points),
        TriangleAABBTree(v, f).get_closest_points(points, hints=[[1, 2], [0, 2], [1, 0]]),
        TriangleAABBTree(v, f, accelerate_distances=False).get_closest_points(
            points, hints=[[1, 2], [0, 2], [1, 0]]
        ),
    ]
    for xyz, rows, squared in variants:
        np.testing.assert_allclose(xyz, default[0])
        np.testing.assert_array_equal(rows, default[1])
        np.testing.assert_allclose(squared, default[2])


def test_aabb_distance_hints_validate_original_index_and_shape():
    v = [[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]]
    f = [[0, 1, 2]]
    tree = TriangleAABBTree(v, f)
    for bad in ([[1, 0]], [[0, 3]], [[-1, 0]], [[0.2, 1.]], [[0, 0, 0]]):
        with pytest.raises(ValueError):
            tree.get_closest_points([[0, 0, 1]], hints=bad)
        with pytest.raises(ValueError):
            TriangleAABBTree(v, f, distance_samples=bad)
    with pytest.raises(ValueError, match="one"):
        tree.get_closest_points([[0, 0, 1], [0, 0, 2]], hints=[[0, 1]])
    with pytest.raises(ValueError, match="acceleration"):
        TriangleAABBTree(v, f, accelerate_distances=False, distance_samples=[[0, 0]])
    assert tree.get_closest_points(np.empty((0, 3)), hints=np.empty((0, 2), dtype=int))[0].shape == (0, 3)


@pytest.mark.parametrize("direction", [1., -1.])
def test_ray_closed_edge_threshold_includes_exact_touch_but_not_one_ulp_outside(direction):
    tree = TriangleAABBTree([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]], [[0, 1, 2]])
    y = np.array([np.nextafter(1., 0.), 1., np.nextafter(1., np.inf)])
    xy = np.column_stack([np.ones(3), y])
    origins = np.column_stack([xy, np.full(3, -2. * direction)])
    through = np.column_stack([xy, np.full(3, -direction)])
    # y = 1 is the exact x + y = 2 boundary, not a tolerance comparison.
    assert tree.get_any_ray_intersections(origins, through) == [0, 0, None]
    for hits in (
        tree.get_first_ray_intersections(origins, through),
        tree.get_any_ray_intersections(origins, through, return_geometry=True),
    ):
        assert hits[2] is None
        for row, (face, points) in enumerate(hits[:2]):
            assert face == 0
            np.testing.assert_array_equal(points, [[1., y[row], 0.]])


def _stacked_triangles(depths):
    vertices = [[x, y, z] for z in depths for x, y in ((0., 0.), (4., 0.), (0., 4.))]
    return vertices, np.arange(len(vertices), dtype=int).reshape(-1, 3)


@pytest.mark.parametrize("distance_init", ["default", "disabled", "sparse_sample"])
def test_layered_first_all_and_any_rays_follow_independent_signed_depths(distance_init):
    # Interleaved face rows and duplicate depths prevent using face index as distance.
    depths = [7., -5., 3., 1., 3., 0., 11., -2., 5., 10., -9., 2., 4.]
    vertices, faces = _stacked_triangles(depths)
    opts = {
        "default": {},
        "disabled": {"accelerate_distances": False},
        "sparse_sample": {"distance_samples": [[6, 2]]},
    }[distance_init]
    tree = TriangleAABBTree(vertices, faces, **opts)
    origins = np.array([[.5, .5, -4.], [.5, .5, 8.], [.5, .5, 3.],
                        [.5, .5, 12.], [4., 4., -4.]])
    directions = np.array([.5, -.5, .5, .5, .5])
    through = origins + np.column_stack([np.zeros((len(origins), 2)), directions])
    expected = [
        [i for i, z in enumerate(depths) if d * (z - p[2]) >= 0.]
        if p[0] >= 0. and p[1] >= 0. and p[0] + p[1] <= 4. else []
        for p, d in zip(origins, directions)
    ]

    def check_geometry(hit, i, possible_faces):
        if not possible_faces:
            assert hit is None
            return
        face, points = hit
        assert face in possible_faces
        np.testing.assert_array_equal(points, [[*origins[i, :2], depths[face]]])

    all_hits = tree.get_all_ray_intersections(origins, through)
    assert [[face for face, _ in row] for row in all_hits] == expected
    any_faces = tree.get_any_ray_intersections(origins, through)
    any_geometry = tree.get_any_ray_intersections(origins, through, return_geometry=True)
    for i, ids in enumerate(expected):
        if ids:
            assert any_faces[i] in ids
        else:
            assert any_faces[i] is None
        check_geometry(any_geometry[i], i, ids)
        for hit in all_hits[i]:
            check_geometry(hit, i, ids)

    for skip in ([], [0, 2, 7], []):
        hits = tree.get_first_ray_intersections(origins, through, skip_face_indices=skip)
        for i, ids in enumerate(expected):
            candidates = [face for face in ids if face not in skip]
            distances = {face: abs(depths[face] - origins[i, 2]) for face in candidates}
            nearest = min(distances.values(), default=float("inf"))
            closest = [face for face in candidates if distances[face] == nearest]
            check_geometry(hits[i], i, closest)


def test_coplanar_any_ray_vertex_touch_is_not_a_segment_and_overlap_order_reverses():
    tree = TriangleAABBTree([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]], [[0, 1, 2]])
    outside = np.nextafter(2., np.inf)
    origins = [[-1., 2., 0.], [3., .5, 0.], [-1., outside, 0.]]
    through = [[0., 2., 0.], [2., .5, 0.], [0., outside, 0.]]
    assert tree.get_any_ray_intersections(origins, through) == [0, 0, None]
    touch, overlap, miss = tree.get_any_ray_intersections(origins, through, return_geometry=True)
    assert touch[0] == overlap[0] == 0 and miss is None
    np.testing.assert_array_equal(touch[1], [[0., 2., 0.]])
    np.testing.assert_array_equal(overlap[1], [[1.5, .5, 0.], [0., .5, 0.]])


@pytest.mark.parametrize("strategy", ["kd", "no_kd", "custom", "hint", "custom_and_hint"])
def test_aabb_distance_search_refines_wrong_seeds_to_analytic_face_edge_and_vertex_minima(strategy):
    depths = [8., 25., 0., -5., 32., -20., -26., 11., 21., -13., 30., -18.]
    vertices, faces = _stacked_triangles(depths)
    kwargs = {}
    if strategy == "no_kd":
        kwargs["accelerate_distances"] = False
    if strategy in ("custom", "custom_and_hint"):
        # A single distant face cannot be returned as an approximate answer.
        kwargs["distance_samples"] = [[4, 2]]
    tree = TriangleAABBTree(vertices, faces, **kwargs)
    q = np.array([[.75, 1.25, .5], [-1., 1., 9.], [2., -1., -4.25],
                  [3., 3., 7.], [-1., -2., -6.], [0., 0., 0.]])
    expected_xyz = [[.75, 1.25, 0.], [0., 1., 8.], [2., 0., -5.],
                    [2., 2., 8.], [0., 0., -5.], [0., 0., 0.]]
    expected_ids = [2, 0, 3, 0, 3, 2]
    expected_square = [.25, 2., 1.5625, 3., 6., 0.]
    idx = np.arange(len(q))
    for order in (idx, idx[::-1]):
        hints = np.tile([6, 1], (len(q), 1)) if "hint" in strategy else None
        xyz, ids, squared = tree.get_closest_points(q[order], hints=hints)
        np.testing.assert_allclose(xyz, np.asarray(expected_xyz)[order], rtol=0., atol=1e-13)
        np.testing.assert_array_equal(ids, np.asarray(expected_ids)[order])
        np.testing.assert_allclose(squared, np.asarray(expected_square)[order], rtol=0., atol=1e-13)


@pytest.mark.parametrize("use_hints", [False, True])
def test_aabb_closest_one_ulp_either_side_of_a_tie_keeps_both_strict_winners(use_hints):
    vertices, faces = _stacked_triangles([2., 0.])
    tree = TriangleAABBTree(vertices, faces)
    z = np.array([np.nextafter(1., 0.), 1., np.nextafter(1., np.inf)])
    q = np.column_stack([np.full((3, 2), .5), z])
    hints = [[0, 1], [0, 2], [1, 0]] if use_hints else None
    xyz, ids, squared = tree.get_closest_points(q, hints=hints)
    assert ids[0] == 1 and ids[2] == 0 and ids[1] in (0, 1)
    np.testing.assert_allclose(xyz[:, :2], q[:, :2], rtol=0., atol=1e-15)
    np.testing.assert_array_equal(xyz[:, 2], np.array([2., 0.])[ids])
    np.testing.assert_allclose(squared, np.minimum(z**2, (2. - z)**2), rtol=0., atol=1e-15)


def test_aabb_distinct_collinear_face_is_rejected_instead_of_removing_its_original_row():
    vertices = [[0., 0., 0.], [2., 0., 0.], [0., 2., 0.],
                [-4., -4., -4.], [-2., -2., -2.], [1., 1., 1.]]
    with pytest.raises(ValueError, match="degenerate"):
        TriangleAABBTree(vertices, [[0, 1, 2], [3, 4, 5]])


def test_first_and_any_aabb_rays_reject_overflowing_direction_from_finite_points():
    tree = TriangleAABBTree([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]], [[0, 1, 2]])
    limit = np.finfo(np.float64).max
    a, b = [[-limit, 0., 0.]], [[limit, 0., 0.]]
    with pytest.raises(ValueError, match="finite direction"):
        tree.get_first_ray_intersections(a, b)
    for geometry in (False, True):
        with pytest.raises(ValueError, match="finite direction"):
            tree.get_any_ray_intersections(a, b, return_geometry=geometry)


@pytest.mark.parametrize("dimension", [2, 3])
def test_aabb_finite_segment_stops_at_the_endpoint_with_a_one_ulp_boundary(dimension):
    x = [np.nextafter(1., 0.), 1., np.nextafter(1., np.inf)]
    if dimension == 2:
        tree = SegmentAABBTree2([[1., 0.]], [[1., 2.]])
        start = [[0., .5]] * 3
        end = [[a, .5] for a in x]
    else:
        tree = TriangleAABBTree([[1., 0., 0.], [1., 2., 0.], [1., 0., 2.]], [[0, 1, 2]])
        start = [[0., .5, .5]] * 3
        end = [[a, .5, .5] for a in x]
    assert tree.get_segment_intersections(start, end) == [[], [0], [0]]
    if dimension == 3:
        hits = tree.get_segment_intersections(start, end, return_geometry=True)
        assert hits[0] == []
        for hit in hits[1:]:
            assert len(hit) == 1 and hit[0][0] == 0
            np.testing.assert_array_equal(hit[0][1], [[1., .5, .5]])
