"""CGAL 6.2.1 官方 PMP 示例的端到端几何回归；只使用新生成的短小夹具。

连续布尔：PMP_Boolean_operations/corefinement_consecutive_bool_op.cpp
以及 corefinement_mesh_union_with_attributes.cpp。
裁剪：PMP_Boolean_operations/mesh_orthogonal_clip_example.cpp。
三角汤：PMP_Boolean_operations/soup_autorefinement.cpp 和
Polygon_mesh_processing/self_intersections_example.cpp。
Hausdorff：Polygon_mesh_processing/hausdorff_bounded_error_distance_example.cpp。
"""

from collections import Counter
from itertools import combinations

import numpy as np
import pytest

from sindre_cgal import booleans
from sindre_cgal.booleans import boolean_chain
from sindre_cgal.booleans import boolean_chain_with_face_source
from sindre_cgal.mesh_clipping import clip_mesh_plane
from sindre_cgal.repair import autorefine
from sindre_cgal.repair import get_self_intersections
from sindre_cgal.repair import has_self_intersections
from sindre_cgal.spatial import ClosedMeshClassifier
from sindre_cgal.spatial import get_mesh_hausdorff_distance


_BOX_VERTICES = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], dtype=float)
_BOX_TRIANGLES = np.array([[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7], [0, 1, 5], [0, 5, 4], [1, 2, 6], [1, 6, 5], [2, 3, 7], [2, 7, 6], [3, 0, 4], [3, 4, 7]], dtype=np.int32)


def _box(lower, upper):
    return np.asarray(lower) + _BOX_VERTICES * (np.asarray(upper) - lower), _BOX_TRIANGLES.copy()


def _signed_volume(vertices, faces):
    """中心化后按有向三角和求体积，避免全局坐标抵消。"""
    t = (vertices - vertices.min(axis=0))[faces]
    return np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2])).sum() / 6


def _embedded_closed_surface(vertices, faces, chi):
    assert vertices.ndim == 2 and vertices.shape[1] == 3 and np.isfinite(vertices).all()
    assert faces.ndim == 2 and faces.shape[1] == 3 and len(faces) > 0
    assert np.array_equal(np.unique(faces), np.arange(len(vertices)))
    forward = Counter((int(u), int(v)) for face in faces for u, v in zip(face, np.roll(face, -1)))
    assert all(n == 1 and u != v and forward[v, u] == 1 for (u, v), n in forward.items())
    assert len(vertices) - len(forward) // 2 + len(faces) == chi
    assert get_self_intersections(vertices, faces).shape == (0, 2)


def _on_source_triangles(vertices, faces, labels, meshes):
    """检查返回的每一面确实是原始来源三角形的子域，不只检查标签范围。"""
    assert labels.shape == (len(faces), 2)
    for rows, (source_id, face_id) in zip(faces, labels):
        assert 0 <= source_id < len(meshes)
        source_v, source_f = meshes[source_id]
        assert 0 <= face_id < len(source_f)
        a, b, c = source_v[source_f[face_id]]
        points = vertices[rows]
        normal = np.cross(b - a, c - a)
        np.testing.assert_allclose((points - a) @ normal, 0.0, atol=1e-10)
        # 输入夹具是二进制分数轴对齐盒；三个内侧半空间可以独立核对。
        for p, q in ((a, b), (b, c), (c, a)):
            assert (np.cross(q - p, points - p) @ normal >= -1e-10).all()


@pytest.mark.parametrize("hybrid", [False, True])
def test_upstream_consecutive_boolean_tracks_late_and_early_original_facets(hybrid):
    # 与官方范例相同，从交集再继续布尔；通过反复经过中间网格检验精确点和来源。
    a = _box((0, 0, 0), (4, 4, 4))
    clip = _box((1, -1, -1), (5, 5, 5))
    tunnel = _box((0, 1, 1), (5, 2, 3))
    side = _box((3, 3, 1), (5, 5, 2))
    meshes = (a, clip, tunnel, side)
    result = boolean_chain_with_face_source(meshes, ("intersection", "difference", "union"), hybrid=hybrid)
    v, f, labels = result
    _embedded_closed_surface(v, f, chi=0)
    # (3×4×4) 减贯穿 (3×1×2)，加旁凸体 (2×2×1)，减相交 (1×1×1)。
    assert _signed_volume(v, f) == pytest.approx(45.0, abs=1e-11)
    _on_source_triangles(v, f, labels, meshes)
    assert set(labels[:, 0]) == {0, 1, 2, 3}
    # 取避开边界的内部、隧道与旁凸体见证点。
    q = np.array([[2, 2.5, 1.5], [2, 1.5, 1.5], [4.5, 4.5, 1.5], [0.5, 2.5, 1.5]])
    np.testing.assert_array_equal(ClosedMeshClassifier(v, f).classify(q), [1, -1, 1, -1])


@pytest.mark.parametrize(("keep", "volume"), [("negative", 1 / 6), ("positive", 5 / 6)])
def test_upstream_exact_clip_through_three_existing_vertices(keep, volume):
    mesh = _box((0, 0, 0), (1, 1, 1))
    plane = [1, 1, 1, -1]
    v, f = clip_mesh_plane(mesh, plane, keep=keep, cap=True)
    _embedded_closed_surface(v, f, chi=2)
    assert _signed_volume(v, f) == pytest.approx(volume, abs=1e-12)
    on_plane = v.sum(axis=1) == 1
    assert {(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)} <= {tuple(p) for p in v[on_plane]}
    assert ((v.sum(axis=1) <= 1) if keep == "negative" else (v.sum(axis=1) >= 1)).all()
    cap = f[on_plane[f].all(axis=1)]
    assert len(cap) > 0
    normal = np.cross(v[cap[:, 1]] - v[cap[:, 0]], v[cap[:, 2]] - v[cap[:, 0]])
    assert np.linalg.norm(normal, axis=1).sum() / 2 == pytest.approx(np.sqrt(3) / 2, abs=1e-12)
    assert ((normal.sum(axis=1) > 0) if keep == "negative" else (normal.sum(axis=1) < 0)).all()


@pytest.mark.parametrize(
    ("adjacency", "crosses"),
    [("vertex", False), ("vertex", True), ("edge", False), ("edge", True)],
    ids=["valid-shared-vertex", "cross-past-shared-vertex", "valid-shared-edge", "overlap-past-shared-edge"],
)
def test_upstream_self_intersection_distinguishes_contact_from_overlap(adjacency, crosses):
    p = [[0, 0, 0], [2, 0, 0], [0, 2, 0]]
    if adjacency == "vertex":
        p += [[0.5, 0.5, -1], [0.5, 0.5, 1]] if crosses else [[0, 0, 1], [1, 1, 1]]
        f = [[0, 1, 2], [0, 3, 4]]
    else:
        p += [[1, 0.5 if crosses else -0.5, 0]]
        f = [[0, 1, 2], [1, 0, 3]]
    expected = np.array([[0, 1]], dtype=np.int32) if crosses else np.empty((0, 2), dtype=np.int32)
    np.testing.assert_array_equal(get_self_intersections(p, f), expected)


def test_upstream_soup_autorefines_three_crossing_sheets_without_erasing_area():
    patch = np.array([[-2, -1], [2, -1], [0, 2]], dtype=float)
    v = np.vstack([np.insert(patch, axis, 0, axis=1) for axis in range(3)])
    f = np.arange(9, dtype=np.int32).reshape(3, 3)
    assert {tuple(pair) for pair in get_self_intersections(v, f)} == set(combinations(range(3), 2))
    nv, nf = autorefine(v, f)
    assert len(nf) > 3 and np.any(np.all(nv == 0, axis=1))
    assert get_self_intersections(nv, nf).shape == (0, 2)
    xyz = nv[nf]
    area = np.linalg.norm(np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]), axis=1) / 2
    plane = np.all(xyz == 0, axis=1)
    assert np.all(np.sum(plane, axis=1) == 1) and np.all(area > 0)
    np.testing.assert_allclose(plane.T @ area, [6, 6, 6], rtol=0, atol=1e-6)


def _refine_same_triangles(vertices, faces):
    """只二分原三角边；每条共享边使用同一个中点，不修改曲面。"""
    refined = vertices.tolist()
    mid = {}
    out = []
    for a, b, c in faces:
        m = []
        for i, j in ((a, b), (b, c), (c, a)):
            edge = (min(i, j), max(i, j))
            if edge not in mid:
                mid[edge] = len(refined)
                refined.append(((vertices[i] + vertices[j]) / 2).tolist())
            m.append(mid[edge])
        u, v, w = m
        out.extend(((a, u, w), (b, v, u), (c, w, v), (u, v, w)))
    return np.asarray(refined), np.asarray(out, dtype=np.int32)


def test_upstream_bounded_hausdorff_tetrahedron_is_invariant_to_surface_tessellation():
    # 官方例子的四点坐标，不复制上游数据文件，也不用顶点最近邻冒充表面距离。
    v = np.array([[0, 0, 0], [2, 0, 0], [1, 1, 1], [1, 0, 2]], dtype=float)
    f = np.array([[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]], dtype=np.int32)
    v2, f2 = _refine_same_triangles(v, f)
    tol = 1e-4
    assert 0 <= get_mesh_hausdorff_distance((v, f), (v2, f2), symmetric=False, error_bound=tol) <= tol
    assert 0 <= get_mesh_hausdorff_distance((v2, f2), (v, f), symmetric=False, error_bound=tol) <= tol
    d = get_mesh_hausdorff_distance((v, f), (v2 + [0, 0, 1], f2), symmetric=True, error_bound=tol)
    assert abs(d - 1) <= tol


@pytest.mark.parametrize("shared_dimension", [0, 1])
def test_upstream_shared_contact_depends_on_vertex_identity(shared_dimension):
    # 官方 self_intersection_triangle_soup_test.cpp 的同坐标、有/无同索引情形。
    # 共享点/边是合法接触；复制相同坐标但不给相同索引时必须报告实际相交。
    vertex = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 2, 0], [1, 2, 0]]
    face = [3, 4, 2]
    if shared_dimension == 1:
        vertex = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, -1, 0]]
        face = [0, 1, 3]
    assert not has_self_intersections(vertex, [[0, 1, 2], face])
    assert get_self_intersections(vertex, [[0, 1, 2], face]).shape == (0, 2)
    all_vertices = vertex + [vertex[i] for i in face]
    i = len(vertex)
    separated = [[0, 1, 2], [i, i + 1, i + 2]]
    assert has_self_intersections(all_vertices, separated)
    np.testing.assert_array_equal(get_self_intersections(all_vertices, separated), [[0, 1]])


def test_upstream_bounded_hausdorff_witness_inside_triangle():
    # test_hausdorff_bounded_error_distance.cpp 的 E2 极值位于三角面内部，
    # 三个输入顶点的最近距离均为 1，错误的顶点采样实现因此会在此处失败。
    upper = np.array([[-1, 1, 1], [0, -1, 1], [1, 1, 1]], dtype=float)
    lower = np.array([[-1, 1, 0], [0, -1, 0], [1, 1, 0], [0, 1, -1], [-0.5, 0, -1], [0.5, 0, -1]], dtype=float)
    lower_faces = [[3, 4, 5], [0, 4, 3], [1, 5, 4], [2, 3, 5]]
    d = get_mesh_hausdorff_distance((upper, [[0, 1, 2]]), (lower, lower_faces), symmetric=False, error_bound=1e-6)
    assert 1.59168 < d < 1.59169


@pytest.mark.parametrize("hybrid", [False, True])
def test_upstream_coincident_cavity_fill_and_subtraction_are_volume_consistent(hybrid):
    # test_corefinement_cavities.cpp：空腔是反向内壳；补料有同一几何边界但剖分不同。
    outer_v, outer_f = _box((0, 0, 0), (4, 4, 4))
    inner_v, inner_f = _box((1, 1, 1), (2, 2, 2))
    cavity = (np.vstack((outer_v, inner_v)), np.vstack((outer_f, inner_f[:, ::-1] + len(outer_v))))
    filler = _refine_same_triangles(inner_v, inner_f)
    filled_v, filled_f = boolean_chain((cavity, filler), ("union",), hybrid=hybrid)
    _embedded_closed_surface(filled_v, filled_f, chi=2)
    assert _signed_volume(filled_v, filled_f) == pytest.approx(64.0)
    empty_v, empty_f = boolean_chain((cavity, filler), ("intersection",), hybrid=hybrid)
    assert empty_v.shape == (0, 3) and empty_f.shape == (0, 3)
    restored_v, restored_f = boolean_chain(((filled_v, filled_f), filler), ("difference",), hybrid=hybrid)
    _embedded_closed_surface(restored_v, restored_f, chi=4)
    assert _signed_volume(restored_v, restored_f) == pytest.approx(63.0)
    np.testing.assert_array_equal(ClosedMeshClassifier(restored_v, restored_f).classify([[1.5, 1.5, 1.5], [2.5, 2.5, 2.5]]), [-1, 1])


@pytest.mark.parametrize("corruption", ["fraction", "nan", "negative", "bounds", "uint64-wrap"])
def test_boolean_indices_are_checked_in_every_marshalling_path(corruption):
    a = _box((0, 0, 0), (1, 1, 1))
    b = _box((0.5, 0, 0), (1.5, 1, 1))
    verts, faces = b
    if corruption == "fraction":
        faces = faces.astype(float) + 0.25
    elif corruption == "nan":
        faces = faces.astype(float)
        faces[0, 0] = np.nan
    elif corruption == "uint64-wrap":
        faces = faces.astype(np.uint64) + np.uint64(2**32)
    else:
        faces = faces.copy()
        faces[0, 0] = -1 if corruption == "negative" else len(verts)
    invalid = verts, faces

    routes = [
        ("pairwise", lambda: booleans.boolean_union_mesh_mesh(a, invalid)),
        ("split", lambda: booleans.split_mesh_mesh(invalid, a)),
        ("edges", lambda: booleans.boolean_union_mesh_mesh_with_edges(a, invalid)),
        ("source", lambda: booleans.boolean_union_mesh_mesh_with_face_source(a, invalid)),
        ("chain", lambda: booleans.boolean_chain((a, invalid), ("union",))),
        ("chain-hybrid", lambda: booleans.boolean_chain((invalid, a), ("union",), hybrid=True)),
        ("chain-source", lambda: booleans.boolean_chain_with_face_source((a, invalid), ("union",))),
        ("chain-source-hybrid", lambda: booleans.boolean_chain_with_face_source((invalid, a), ("union",), hybrid=True)),
        # 单个刀具的越界面号可能在合并后的全局范围内，仍须在局部操作数处拒绝。
        ("combined-cutters", lambda: booleans.boolean_difference_mesh_meshes(a, (invalid, b))),
    ]
    for route, call in routes:
        with pytest.raises(ValueError, match="integer face indices|index out of range"):
            try:
                call()
            except ValueError:
                raise
            else:
                pytest.fail(f"{route} accepted {corruption}")


def test_both_operands_are_checked_even_if_empty_identity_would_discard_input():
    v, f = _box((0, 0, 0), (1, 1, 1))
    empty = (v[:0], f[:0])
    bad = (v, f.astype(float) + 0.5)
    with pytest.raises(ValueError, match="integer face indices"):
        booleans.boolean_intersection_mesh_mesh(empty, bad)
    with pytest.raises(ValueError, match="integer face indices"):
        booleans.boolean_chain_with_face_source((bad, empty), ("intersection",))


def test_empty_boolean_operands_never_enter_the_native_backend(monkeypatch):
    class NoNativeEmptyDispatch:
        def __getattr__(self, name):
            pytest.fail(f"Empty operands reached native method {name}")

    monkeypatch.setattr(booleans, "_booleans", NoNativeEmptyDispatch())
    v, f = _box((0, 0, 0), (1, 1, 1))
    rows = [v.tolist(), tuple(tuple(int(i) for i in row) for row in f)]
    shaped_empty = np.empty((0, 3)), np.empty((0, 3))
    empty_list = [], []
    empty_faces = v, []
    for out_v, out_f in (
        booleans.boolean_union_mesh_mesh(shaped_empty, rows),
        booleans.boolean_difference_mesh_mesh(rows, empty_list),
        booleans.split_mesh_mesh(rows, empty_faces),
        booleans.boolean_difference_mesh_meshes(rows, ()),
        booleans.boolean_difference_mesh_meshes(rows, (empty_faces, shaped_empty)),
        booleans.boolean_chain((rows, empty_list), ("xor",), hybrid=True),
    ):
        np.testing.assert_array_equal(out_v, v)
        np.testing.assert_array_equal(out_f, f)
        assert not np.shares_memory(out_v, v) and not np.shares_memory(out_f, f)

    for out_v, out_f in (
        booleans.boolean_union_mesh_mesh(shaped_empty, empty_list),
        booleans.boolean_difference_mesh_mesh(empty_list, rows),
        booleans.boolean_intersection_mesh_mesh(rows, empty_faces),
        booleans.split_mesh_mesh(empty_list, rows),
        booleans.boolean_chain((rows, empty_faces, rows), ("intersection", "difference")),
    ):
        assert out_v.shape == (0, 3) and out_f.shape == (0, 3)

    out_v, out_f, edges = booleans.boolean_union_mesh_mesh_with_edges(rows, shaped_empty)
    np.testing.assert_array_equal(out_f, f)
    assert edges.shape == (0, 2)
    out_v, out_f, sources = booleans.boolean_union_mesh_mesh_with_face_source(empty_list, rows)
    np.testing.assert_array_equal(sources, np.c_[np.ones(len(f), dtype=int), np.arange(len(f))])
    out_v, out_f, sources = booleans.boolean_chain_with_face_source((rows, shaped_empty, rows), ("intersection", "union"))
    np.testing.assert_array_equal(sources, np.c_[np.full(len(f), 2), np.arange(len(f))])


@pytest.mark.parametrize("hybrid", [False, True])
def test_sources_keep_original_ids_after_explicit_empty_operands_are_removed(hybrid):
    a = _box((0, 0, 0), (1, 1, 1))
    b = _box((2, 0, 0), (3, 1, 1))
    unused = _box((8, 0, 0), (9, 1, 1))
    empty = np.empty((0, 3)), np.empty((0, 3), dtype=np.int32)
    meshes = (unused, empty, a, empty, b)
    ops = ("intersection", "union", "difference", "union")
    v, f, source = booleans.boolean_chain_with_face_source(meshes, ops, hybrid=hybrid)
    _embedded_closed_surface(v, f, chi=4)
    assert _signed_volume(v, f) == pytest.approx(2.0)
    assert set(source[:, 0]) == {2, 4}
    _on_source_triangles(v, f, source, meshes)


def test_combined_index_limit_is_checked_before_native_offsets(monkeypatch):
    a = _box((0, 0, 0), (1, 1, 1))
    b = _box((2, 0, 0), (3, 1, 1))
    # 给同一代码路径一个小上限，无须分配数十亿顶点。
    monkeypatch.setattr(booleans, "_INT32_INDEX_LIMIT", 12)
    with pytest.raises(ValueError, match="Combined mesh exceeds int32"):
        booleans.boolean_chain((a, b), ("union",))
    with pytest.raises(ValueError, match="Combined mesh exceeds int32"):
        booleans.boolean_chain_with_face_source((a, b), ("union",), hybrid=True)
    with pytest.raises(ValueError, match="Combined mesh exceeds int32"):
        booleans.boolean_difference_mesh_meshes(a, (a, b))
