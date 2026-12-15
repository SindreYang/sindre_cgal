"""四面体重网格的标签、拓扑、边界和异常回归。"""

from collections import defaultdict
from itertools import combinations
from itertools import permutations
from itertools import product

import numpy as np
import pytest

from sindre_cgal.tetrahedral_remeshing import remesh_tetrahedra


SIMPLEX = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
SINGLE = np.array([[0, 1, 2, 3]])


def signed_volume(v, t):
    a, b, c, d = v[t].transpose(1, 0, 2)
    return np.linalg.det(np.stack((b-a, c-a, d-a), axis=1)) / 6


def surfaces(v, t, labels):
    adjacent = defaultdict(list)
    for tet, label in zip(t, labels):
        for face in combinations(tet, 3):
            adjacent[tuple(sorted(face))].append(int(label))
    assert all(len(a) in (1, 2) for a in adjacent.values())
    return {
        (tuple(sorted(map(tuple, v[list(f)]))), tuple(sorted(a if len(a) == 2 else a + [0])))
        for f, a in adjacent.items() if len(a) == 1 or a[0] != a[1]
    }


def lattice(n, occupied):
    # 同一体素分解的共用面使用相同的对角线。
    index = {}
    t, labels = [], []
    for cell in product(range(n), repeat=3):
        label = occupied(cell)
        if not label:
            continue
        for axes in permutations(range(3)):
            p = list(cell)
            row = [index.setdefault(tuple(p), len(index))]
            for axis in axes:
                p[axis] += 1
                row.append(index.setdefault(tuple(p), len(index)))
            t.append(row)
            labels.append(label)
    return np.array(list(index), dtype=float), np.array(t), np.array(labels)


def test_positive_orientation_and_no_input_changes():
    t = SINGLE[:, ::-1].copy()
    t[0, [0, 1]] = t[0, [1, 0]]
    v, f, label = remesh_tetrahedra(SIMPLEX, t, 0.7)
    assert v.dtype == np.float64 and f.dtype == label.dtype == np.int32
    assert label.tolist() == [1]
    assert signed_volume(v, f) == pytest.approx([1/6])
    assert surfaces(v, f, label) == surfaces(SIMPLEX, SINGLE, [1])
    assert np.array_equal(t, [[2, 3, 1, 0]])


def test_protected_material_interface():
    p, t, labels = lattice(2, lambda pos: 3 if pos[0] == 0 else 7)
    v, f, m = remesh_tetrahedra(p, t, 0.72, labels=labels, iterations=2)
    assert surfaces(v, f, m) == surfaces(p, t, labels)
    volumes = signed_volume(v, f)
    assert (volumes > 0).all()
    assert set(m) == {3, 7}
    assert volumes[m == 3].sum() == pytest.approx(4)
    assert volumes[m == 7].sum() == pytest.approx(4)


def test_opt_in_boundary_refinement():
    v, f, m = remesh_tetrahedra(SIMPLEX, SINGLE, 0.40, remesh_boundaries=True)
    assert len(f) > len(SINGLE)
    assert np.all(m == 1)
    volumes = signed_volume(v, f)
    assert (volumes > 0).all()
    # 可移动边界时 CGAL 投影近似原形，体积并非不变量。
    assert volumes.sum() == pytest.approx(1/6, rel=0.08)


@pytest.mark.parametrize("world_offset", [2**50, 2**52, -(2**53), 2**54])
def test_boundary_refinement_at_large_offset(world_offset):
    # 原生 EPICK 投影射线以两个点储存。此量级下，单位法向的小分量会
    # 在 p + n 时被舍掉；旧实现把退化射线送进共面相交并触发断言。
    origin = float(world_offset)
    side = 128.0
    model = SIMPLEX * side + origin
    v, f, m = remesh_tetrahedra(model, SINGLE, 0.40 * side, remesh_boundaries=True)
    local = (v - origin) / side
    assert len(f) > len(SINGLE) and np.all(m == 1)
    volumes = signed_volume(local, f)
    assert (volumes > 0).all()
    assert volumes.sum() == pytest.approx(1/6, rel=0.08)
    faces = surfaces(local, f, m)
    boundary_edges = defaultdict(int)
    for triangle, _ in faces:
        for edge in combinations(triangle, 2):
            boundary_edges[edge] += 1
        for x, y, z in triangle:
            # 按该世界坐标的浮点单位复检真实返回数组，不允许投影任意漂移。
            assert min(abs(x), abs(y), abs(z), abs(x+y+z-1)) <= 3 * np.spacing(abs(origin)) / side
    assert set(boundary_edges.values()) == {2}
    protected_v, protected_f, protected_m = remesh_tetrahedra(model, SINGLE, 0.40 * side)
    assert surfaces(protected_v, protected_f, protected_m) == surfaces(model, SINGLE, [1])


def test_opt_in_preserves_and_splits_all_six_ridges():
    v, f, m = remesh_tetrahedra(SIMPLEX, SINGLE, 0.40, remesh_boundaries=True)
    boundary_edges = {
        tuple(sorted(edge))
        for triangle, _ in surfaces(v, f, m)
        for edge in combinations(triangle, 2)
    }
    for a, b in combinations(SIMPLEX, 2):
        d = b - a
        nodes = {}
        for point in v:
            t = np.dot(point - a, d) / np.dot(d, d)
            if 0 <= t <= 1 and np.allclose(point, a+t*d, rtol=0, atol=1e-12):
                nodes[float(t)] = tuple(point)
        keys = sorted(nodes)
        assert keys[0] == 0 and keys[-1] == 1
        assert len(keys) >= 3
        assert all(tuple(sorted((nodes[i], nodes[j]))) in boundary_edges for i,j in zip(keys, keys[1:]))
    assert signed_volume(v, f).sum() == pytest.approx(1/6, abs=1e-12)


def test_opt_in_does_not_pin_coplanar_surface_fan():
    # 面内部的非均匀顶点不构成折线，原生光顺/合并可以修改它。
    inside_face = np.array([0.03, 0.02, 0.0])
    points = np.vstack([SIMPLEX, inside_face])
    cells = np.array([[0, 1, 4, 3], [1, 2, 4, 3], [2, 0, 4, 3]])
    v, f, m = remesh_tetrahedra(points, cells, 0.40, remesh_boundaries=True)
    assert not np.any(np.all(v == inside_face, axis=1))
    assert len(f) > 3 and (signed_volume(v, f) > 0).all()
    assert signed_volume(v, f).sum() == pytest.approx(1/6, rel=0.08)
    assert np.all(m == 1)


def test_boundary_refinement_rejects_output_rounding_collapse():
    # 单位体仍可由世界坐标精确表示；但较细顶点在该 float64 网格中会重合。
    model = SIMPLEX + float(2**52)
    with pytest.raises(RuntimeError, match="Coincident|inverted tetrahedron"):
        remesh_tetrahedra(model, SINGLE, 0.40, remesh_boundaries=True)


def test_nonconvex_domain_is_not_filled():
    p, t, labels = lattice(2, lambda pos: 1 if pos[0] == 0 or pos[1] == 0 else 0)
    v, f, m = remesh_tetrahedra(p, t, 0.72)
    assert surfaces(v, f, m) == surfaces(p, t, labels)
    assert signed_volume(v, f).sum() == pytest.approx(6)


def test_disconnected_components():
    p = np.vstack((SIMPLEX, SIMPLEX + 3))
    t = np.vstack((SINGLE, SINGLE + 4))
    v, f, m = remesh_tetrahedra(p, t, 0.72, labels=[3, 7])
    assert surfaces(v, f, m) == surfaces(p, t, [3, 7])
    assert signed_volume(v, f).sum() == pytest.approx(1/3)


@pytest.mark.parametrize(
    "t",
    [np.empty((0, 4), dtype=int), [[0, 1, 2]], [[-1, 0, 1, 2]],
     [[0, 1, 2, 4]], [[0., 1., 2., 3.]], [[0, 1, 2, 2]],
     np.array([[0, 1, 2, 2**64-1]], dtype=np.uint64), [[0, 1, 2, 3], [3, 2, 1, 0]]],
)
def test_bad_tetrahedra(t):
    with pytest.raises(ValueError):
        remesh_tetrahedra(SIMPLEX, t, 0.6)


@pytest.mark.parametrize("labels", [[], [0], [1.0], [-1], [2**31], [[1]], [True]])
def test_bad_labels(labels):
    with pytest.raises(ValueError):
        remesh_tetrahedra(SIMPLEX, SINGLE, 0.6, labels=labels)


@pytest.mark.parametrize("target", [0, -1, np.nan, np.inf, 1e-200, 1e300])
def test_bad_size(target):
    with pytest.raises(ValueError):
        remesh_tetrahedra(SIMPLEX, SINGLE, target)


def test_bad_topology():
    with pytest.raises(ValueError, match="Unused vertex"):
        remesh_tetrahedra(np.vstack((SIMPLEX, [1, 1, 1])), SINGLE, 0.6)
    with pytest.raises(ValueError, match="Coincident"):
        remesh_tetrahedra(np.vstack((SIMPLEX, SIMPLEX[0])), SINGLE, 0.6)
    with pytest.raises(ValueError, match="Degenerate"):
        remesh_tetrahedra(np.vstack((SIMPLEX[:3], [1, 1, 0])), SINGLE, 0.6)
    with pytest.raises(ValueError, match="overlap"):
        remesh_tetrahedra(np.vstack((SIMPLEX, [0, 0, 2])),
                         [[0, 1, 2, 3], [0, 1, 2, 4]], 0.6)
    with pytest.raises(ValueError, match="Nonmanifold tetrahedral facet"):
        remesh_tetrahedra(np.vstack((SIMPLEX, [0, 0, -1], [0, 0, 2])),
                         [[0, 1, 2, 3], [0, 1, 2, 4], [0, 1, 2, 5]], 0.6)
    with pytest.raises(ValueError, match="vertex neighborhood"):
        remesh_tetrahedra(np.vstack((SIMPLEX, -SIMPLEX[1:])),
                         [[0, 1, 2, 3], [0, 4, 5, 6]], 0.6)


@pytest.mark.parametrize("remesh_boundaries,on_surface,offset", [
    (False, False, 0.0), (True, False, 0.0), (True, True, 0.0),
    (True, True, 32.0),
])
def test_explicit_fixed_vertex_survives_nontrivial_remesh(remesh_boundaries, on_surface, offset):
    if on_surface:
        point = [0.03, 0.02, 0.0]
        cells = np.array([[0, 1, 4, 3], [1, 2, 4, 3], [2, 0, 4, 3]])
    else:
        point = [0.03, 0.02, 0.04]
        cells = np.array([(*face, 4) for face in combinations(range(4), 3)])
    points = np.vstack([SIMPLEX, point]) + offset
    # 未限制时此顶点确实消失或被移动，避免使用本来就受保护的尖角。
    plain, _, _ = remesh_tetrahedra(points, cells, 0.40, iterations=2,
                                    remesh_boundaries=remesh_boundaries)
    assert not np.any(np.all(plain == points[4], axis=1))
    v, f, m = remesh_tetrahedra(points, cells, 0.40, iterations=2,
                                remesh_boundaries=remesh_boundaries,
                                fixed_vertex_indices=[np.int64(4), 4])
    assert np.count_nonzero(np.all(v == points[4], axis=1)) == 1
    assert len(f) > len(cells) and np.all(m == 1)
    assert (signed_volume(v, f) > 0).all()
    if not remesh_boundaries:
        assert surfaces(v, f, m) == surfaces(points, cells, np.ones(len(cells), dtype=int))


def test_empty_fixed_vertex_indices_keep_default():
    old = remesh_tetrahedra(SIMPLEX, SINGLE, 0.7)
    new = remesh_tetrahedra(SIMPLEX, SINGLE, 0.7, fixed_vertex_indices=[])
    assert all(np.array_equal(a, b) for a, b in zip(old, new))


@pytest.mark.parametrize("indices", [[-1], [4], [2**64], [1.0], [True], [1, np.bool_(True)], [[0]], 0])
def test_bad_fixed_vertex_indices(indices):
    with pytest.raises(ValueError, match="fixed vertex|Fixed tetrahedral vertex"):
        remesh_tetrahedra(SIMPLEX, SINGLE, 0.7, fixed_vertex_indices=indices)
