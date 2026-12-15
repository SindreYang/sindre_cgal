"""CGAL 定孔补片：多孔隔离、缝边和非平面约束。"""

import numpy as np
import pytest

from sindre_cgal.mesh_hole_filling import fill_and_fair_mesh_hole, fill_mesh_hole, get_mesh_boundary_loops


def planar_patch():
    n = 9
    ix, iy = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    v = np.column_stack((ix.ravel(), iy.ravel(), np.zeros(n * n)))
    f = []
    for i in range(n - 1):
        for j in range(n - 1):
            if (i, j) in {(2, 2), (5, 5)}:
                continue
            a = i * n + j
            f.extend(([a, a + n, a + n + 1], [a, a + n + 1, a + 1]))
    return v, np.array(f)


def tube(res=4, *, nonplanar=False):
    ids, faces = {}, []
    # 五面/六面并非预设：四侧各按二维规则网格三角化，顶部和底部均不加面。
    for axis in (0, 1):
        a, b = (axis + 1) % 3, (axis + 2) % 3
        for side in (-1, 1):
            for i in range(res):
                for j in range(res):
                    corners = []
                    for sa, sb in [(0, 0), (1, 0), (1, 1), (0, 1)]:
                        xyz = [0, 0, 0]
                        xyz[axis], xyz[a], xyz[b] = (res if side > 0 else 0), i + sa, j + sb
                        xyz = tuple(xyz)
                        corners.append(ids.setdefault(xyz, len(ids)))
                    triangles = [[corners[0], corners[1], corners[2]], [corners[0], corners[2], corners[3]]]
                    faces.extend(triangles if side > 0 else [tri[::-1] for tri in triangles])
    v = np.array(list(ids), dtype=float) / res
    if nonplanar:
        v[:, 2] *= 1 + 0.12 * v[:, 0] * (1 - v[:, 1]) - 0.15 * v[:, 1] + 0.09 * np.sin(np.pi * v[:, 0])
    return v, np.array(faces)


def bevel_mask(v, loop):
    return v[loop, 2].min() > 0.6


def disk_and_seam(mesh, result, ring):
    v, f = mesh
    np.testing.assert_array_equal(result.vertices[: len(v)], v)
    np.testing.assert_array_equal(result.faces[: len(f)], f)
    np.testing.assert_array_equal(result.patch_face_indices, np.arange(len(f), len(result.faces)))
    np.testing.assert_array_equal(result.patch_vertex_indices, np.arange(len(v), len(result.vertices)))

    patch = result.faces[result.patch_face_indices]
    e = np.sort(np.vstack((patch[:, [0, 1]], patch[:, [1, 2]], patch[:, [2, 0]])), axis=1)
    unique, counts = np.unique(e, axis=0, return_counts=True)
    assert counts.min() == 1 and counts.max() <= 2
    observed = {tuple(edge) for edge in unique[counts == 1]}
    expected = {tuple(sorted((a, b))) for a, b in zip(ring, np.roll(ring, -1))}
    assert observed == expected
    used = set(patch.ravel())
    assert used == set(ring) | set(result.patch_vertex_indices)
    assert len(used) - len(unique) + len(patch) == 1


def test_exact_selected_loop_with_two_unselected_loops():
    mesh = planar_patch()
    before = get_mesh_boundary_loops(mesh)
    assert sorted(map(len, before)) == [4, 4, 32]
    for loop in before:
        assert loop.dtype == np.int32 and loop[0] == loop.min()
    target = min((loop for loop in before if len(loop) == 4), key=lambda loop: loop[0])
    rotated = np.roll(target[::-1], 2)
    result = fill_mesh_hole(mesh, np.r_[rotated, rotated[0]])
    assert len(result.patch_face_indices) == 2
    assert len(result.patch_vertex_indices) == 0
    disk_and_seam(mesh, result, target)
    after = get_mesh_boundary_loops((result.vertices, result.faces))
    assert [a.tolist() for a in after] == [a.tolist() for a in before if not np.array_equal(a, target)]
    # 另一孔可独立补，不重新创建已存在的补片。
    second = next(a for a in after if len(a) == 4)
    again = fill_mesh_hole((result.vertices, result.faces), second)
    disk_and_seam((result.vertices, result.faces), again, second)
    assert [len(a) for a in get_mesh_boundary_loops((again.vertices, again.faces))] == [32]


@pytest.mark.parametrize("nonplanar,refine", [(False, False), (False, True), (True, False), (True, True)])
def test_planar_and_nonplanar_tube_caps_only_one_end(nonplanar, refine):
    mesh = tube(nonplanar=nonplanar)
    v, _ = mesh
    original = tuple(a.copy() for a in mesh)
    loops = get_mesh_boundary_loops(mesh)
    assert [len(a) for a in loops] == [16, 16]
    target = next(loop for loop in loops if bevel_mask(v, loop))
    other = next(loop for loop in loops if not bevel_mask(v, loop))
    result = fill_mesh_hole(mesh, target, refine=refine, density=2.0, prefer_planar=not nonplanar)
    disk_and_seam(mesh, result, target)
    if refine:
        assert len(result.patch_vertex_indices) > 0
        assert len(result.patch_face_indices) > len(target) - 2
    else:
        assert len(result.patch_vertex_indices) == 0
        assert len(result.patch_face_indices) == len(target) - 2
    remaining = get_mesh_boundary_loops((result.vertices, result.faces))
    assert len(remaining) == 1
    np.testing.assert_array_equal(remaining[0], other)
    for a, b in zip(original, mesh):
        np.testing.assert_array_equal(a, b)


def test_closed_mesh_has_no_loop_and_cannot_fill_again():
    mesh = tube(res=2)
    while boundary := get_mesh_boundary_loops(mesh):
        r = fill_mesh_hole(mesh, boundary[0])
        mesh = r.vertices, r.faces
    assert get_mesh_boundary_loops(mesh) == []
    with pytest.raises(ValueError, match="complete boundary"):
        fill_mesh_hole(mesh, [0, 1, 2])


def test_outer_ring_of_flat_patch_is_not_filled_over_existing_surface():
    mesh = planar_patch()
    outside = max(get_mesh_boundary_loops(mesh), key=len)
    with pytest.raises(RuntimeError):
        fill_mesh_hole(mesh, outside)
    assert len(get_mesh_boundary_loops(mesh)) == 3


@pytest.mark.parametrize(
    "bad",
    [
        "empty",
        "partial",
        "permuted",
        "repeat",
        "mixed",
        "negative",
        "overflow",
        "float",
        "bool",
        "density",
        "refine",
    ],
)
def test_invalid_boundary_arguments(bad):
    mesh = tube()
    a, b = get_mesh_boundary_loops(mesh)
    opts = {}
    if bad == "empty":
        a = []
    if bad == "partial":
        a = a[:-1]
    if bad == "permuted":
        a = a.copy()
        a[1], a[2] = a[2], a[1]
    if bad == "repeat":
        a = np.r_[a[:3], a[1:]]
    if bad == "mixed":
        a = np.r_[a[:3], b[3:]]
    if bad == "negative":
        a = np.r_[-1, a[1:]]
    if bad == "overflow":
        a = a.astype(np.uint64)
        a[0] = 2**63
    if bad == "float":
        a = a.astype(float)
    if bad == "bool":
        a = np.ones(len(a), dtype=bool)
    if bad == "density":
        opts["density"] = 6.0
    if bad == "refine":
        opts["refine"] = 1
    with pytest.raises((ValueError, TypeError)):
        fill_mesh_hole(mesh, a, **opts)


@pytest.mark.parametrize("distance", [-1.0, np.inf, -np.inf, np.nan])
def test_hole_planarity_threshold_rejects_invalid_distance(distance):
    mesh = planar_patch()
    ring = next(loop for loop in get_mesh_boundary_loops(mesh) if len(loop) == 4)
    with pytest.raises(ValueError, match="finite and non-negative"):
        fill_mesh_hole(mesh, ring, threshold_distance=distance)


@pytest.mark.parametrize("distance", [True, "0.1", 1j])
def test_hole_planarity_threshold_rejects_nonreal_distance(distance):
    mesh = planar_patch()
    ring = next(loop for loop in get_mesh_boundary_loops(mesh) if len(loop) == 4)
    with pytest.raises(TypeError, match="real number"):
        fill_mesh_hole(mesh, ring, threshold_distance=distance)


def test_hole_planarity_threshold_requires_planar_preference():
    mesh = planar_patch()
    ring = next(loop for loop in get_mesh_boundary_loops(mesh) if len(loop) == 4)
    with pytest.raises(ValueError, match="prefer_planar=True"):
        fill_mesh_hole(mesh, ring, prefer_planar=False, threshold_distance=0.0)


def test_hole_planarity_threshold_falls_back_to_native_3d():
    mesh = tube(nonplanar=True)
    ring = next(loop for loop in get_mesh_boundary_loops(mesh) if bevel_mask(mesh[0], loop))
    expected = fill_mesh_hole(mesh, ring, prefer_planar=False)
    actual = fill_mesh_hole(mesh, ring, threshold_distance=0.0)
    for a, b in zip(actual, expected):
        np.testing.assert_array_equal(a, b)
    disk_and_seam(mesh, actual, ring)


@pytest.mark.parametrize("use_delaunay", [None, 0, "false"])
def test_hole_delaunay_switch_requires_boolean(use_delaunay):
    mesh = planar_patch()
    ring = next(loop for loop in get_mesh_boundary_loops(mesh) if len(loop) == 4)
    with pytest.raises(TypeError, match="use_delaunay"):
        fill_mesh_hole(mesh, ring, use_delaunay=use_delaunay)


def test_hole_rejects_all_searches_disabled():
    mesh = planar_patch()
    ring = next(loop for loop in get_mesh_boundary_loops(mesh) if len(loop) == 4)
    with pytest.raises(ValueError, match="At least one hole triangulation search"):
        fill_mesh_hole(mesh, ring, prefer_planar=False, use_delaunay=False)


def test_hole_planar_search_can_run_without_3d_delaunay():
    mesh = planar_patch()
    loops = get_mesh_boundary_loops(mesh)
    ring = next(loop for loop in loops if len(loop) == 4)
    result = fill_mesh_hole(mesh, ring, threshold_distance=0.0, use_delaunay=False)
    disk_and_seam(mesh, result, ring)
    assert len(result.patch_face_indices) == 2
    after = get_mesh_boundary_loops((result.vertices, result.faces))
    assert [loop.tolist() for loop in after] == [
        loop.tolist() for loop in loops if not np.array_equal(loop, ring)
    ]


def test_hole_nonplanar_fallback_respects_3d_delaunay_switch():
    mesh = tube(nonplanar=True)
    ring = next(loop for loop in get_mesh_boundary_loops(mesh) if bevel_mask(mesh[0], loop))
    expected = fill_mesh_hole(mesh, ring, threshold_distance=0.0)
    actual = fill_mesh_hole(mesh, ring, threshold_distance=0.0, use_delaunay=True)
    for a, b in zip(actual, expected):
        np.testing.assert_array_equal(a, b)
    with pytest.raises(RuntimeError, match="no valid triangulation"):
        fill_mesh_hole(mesh, ring, threshold_distance=0.0, use_delaunay=False)


@pytest.mark.parametrize("continuity,error", [(True, TypeError), (0.5, TypeError), (-1, ValueError), (3, ValueError)])
def test_hole_fairing_requires_c0_c1_or_c2(continuity, error):
    mesh = tube()
    ring = get_mesh_boundary_loops(mesh)[0]
    with pytest.raises(error, match="fairing_continuity"):
        fill_and_fair_mesh_hole(mesh, ring, fairing_continuity=continuity)


def test_hole_fairing_only_moves_new_patch_vertices():
    mesh = tube(nonplanar=True)
    loops = get_mesh_boundary_loops(mesh)
    ring = next(loop for loop in loops if bevel_mask(mesh[0], loop))
    other = next(loop for loop in loops if not bevel_mask(mesh[0], loop))
    before = fill_mesh_hole(mesh, ring, refine=True, density=2.0, prefer_planar=False)
    after = fill_and_fair_mesh_hole(mesh, ring, density=2.0, prefer_planar=False, fairing_continuity=np.int32(0))
    assert after.fairing_succeeded is True
    disk_and_seam(mesh, after.patch, ring)
    np.testing.assert_array_equal(after.patch.faces, before.faces)
    np.testing.assert_array_equal(after.patch.patch_vertex_indices, before.patch_vertex_indices)
    assert np.max(np.abs(after.patch.vertices[before.patch_vertex_indices]
                         - before.vertices[before.patch_vertex_indices])) > 1e-10
    remaining = get_mesh_boundary_loops((after.patch.vertices, after.patch.faces))
    assert len(remaining) == 1
    np.testing.assert_array_equal(remaining[0], other)
