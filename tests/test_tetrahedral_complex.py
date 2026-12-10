"""原生 TDS 有向剖分邻接和边星的独立验算。"""

from collections import defaultdict
from itertools import combinations, permutations

import numpy as np
import pytest

from sindre_cgal.tetrahedral_complex import get_tetrahedral_incidence


POINTS = np.array([[0, 0, -1], [0, 0, 1], [1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]], float)
CELLS = np.array([[0, 1, 2, 3], [0, 1, 3, 4], [0, 1, 4, 5], [0, 1, 5, 2]])


def verify(points, cells):
    """按原数组枚举组合并独立核对拓扑。"""
    faces, owners, ids, neighbors, edges, offsets, star = get_tetrahedral_incidence(points, cells)
    assert all(x.dtype == np.int32 for x in (faces, owners, ids, neighbors, edges, offsets, star))
    by_face = defaultdict(list)
    by_edge = defaultdict(list)
    for row, t in enumerate(cells):
        for s in range(4):
            by_face[tuple(sorted(np.delete(t, s)))].append((row, s))
        for pair in combinations(sorted(t), 2):
            by_edge[pair].append(row)
    assert len(faces) == len(by_face)
    assert [tuple(e) for e in edges] == sorted(by_edge)
    for i, f in enumerate(faces):
        c0, c1 = by_face[tuple(sorted(f))][0], (-1, -1)
        if len(by_face[tuple(sorted(f))]) == 2:
            c1 = by_face[tuple(sorted(f))][1]
        assert list(owners[i]) == [c0[0], c1[0]]
        assert ids[c0] == i and neighbors[c0] == c1[0]
        a, b, c = points[f]
        assert np.dot(np.cross(b - a, c - a), points[cells[c0]] - a) < 0
        if c1[0] != -1:
            assert ids[c1] == i and neighbors[c1] == c0[0]
            assert np.dot(np.cross(b - a, c - a), points[cells[c1]] - a) > 0
    for i, edge in enumerate(edges):
        ring = list(star[offsets[i]:offsets[i + 1]])
        assert sorted(ring) == by_edge[tuple(edge)]
        assert all(b in neighbors[a] for a, b in zip(ring, ring[1:]))
        exterior = any(
            c1 == -1 and set(edge) <= set(f) for f, (_, c1) in zip(faces, owners)
        )
        if not exterior:
            assert ring[0] == min(ring) and ring[0] in neighbors[ring[-1]]
        else:
            assert all(any(c1 == -1 and c0 == tip and set(edge) <= set(f)
                           for f, (c0, c1) in zip(faces, owners)) for tip in (ring[0], ring[-1]))
    return faces, owners, ids, neighbors, edges, offsets, star


@pytest.mark.parametrize("count", [1, 2, 3, 4])
def test_fan(count):
    """边界扇、闭合环、重复执行稳定性。"""
    cells = CELLS[:count].copy()
    before = cells.copy()
    actual = verify(POINTS, cells)
    repeat = get_tetrahedral_incidence(POINTS, cells)
    assert all(np.array_equal(x, y) for x, y in zip(actual, repeat))
    np.testing.assert_array_equal(cells, before)


def test_all_input_orientations():
    """任意单元顶点排列保留相同边环方向，但面仍按原始槽位。"""
    base = get_tetrahedral_incidence(POINTS, CELLS)
    for order in permutations(range(4)):
        result = verify(POINTS, CELLS[:, order])
        for a, b in zip(base[4:], result[4:]):
            np.testing.assert_array_equal(a, b)


def test_interior_vertex_and_disjoint_component():
    """内部顶点无虚锥连接；独立体组件无需接合。"""
    corners = np.array([[0, 0, 0], [4, 0, 0], [0, 4, 0], [0, 0, 4]])
    vertices = np.vstack([corners, [1, 1, 1], corners + 10])
    cells = np.array([[4, *i] for i in combinations(range(4), 3)] + [[5, 6, 7, 8]])
    _, owners, *_ = verify(vertices, cells)
    assert np.count_nonzero(owners[:, 1] == -1) == 8


def test_empty():
    """无单元时仍有 CSR 起点。"""
    result = get_tetrahedral_incidence(POINTS, np.empty((0, 4), np.int64))
    assert [a.shape for a in result] == [(0, 3), (0, 2), (0, 4), (0, 4), (0, 2), (1,), (0,)]
    assert result[-2].tolist() == [0]


@pytest.mark.parametrize(("cells", "message"), [
    ([[0, 1, 2, 2]], "Degenerate"),
    ([[2, 3, 4, 5]], "Degenerate"),
    ([[0, 1, 2, 3], [3, 0, 2, 1]], "Duplicate"),
    ([[0, 1, 2, 3], [0, 1, 4, 5]], "Nonmanifold"),
    ([[-1, 1, 2, 3]], "range"),
    ([[0, 1, 2, 2**32]], "range"),
    ([[0.0, 1.0, 2.0, 3.0]], "integer"),
])
def test_invalid(cells, message):
    """输入错误不会交给不安全的原生循环。"""
    with pytest.raises(ValueError, match=message):
        get_tetrahedral_incidence(POINTS, cells)


def test_two_cells_same_side_and_third_owner():
    """共享面禁止重叠朝向和三单元共面接合。"""
    vertices = np.vstack([POINTS, [1, 1, 0], [2, -1, 0]])
    with pytest.raises(ValueError, match="same side"):
        get_tetrahedral_incidence(vertices, [[0, 1, 2, 3], [0, 1, 2, 6]])
    with pytest.raises(ValueError, match="Nonmanifold tetrahedral face"):
        get_tetrahedral_incidence(vertices, [[0, 1, 2, 3], [0, 1, 2, 5], [0, 1, 2, 7]])


def test_nonfinite_and_pinched_vertex():
    """有限数验证，检查只靠单点接触的两个边界扇。"""
    bad = POINTS.copy()
    bad[0, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        get_tetrahedral_incidence(bad, CELLS)
    vertices = np.vstack([POINTS, [-5, 0, -1], [0, -5, -1], [0, 0, -5]])
    with pytest.raises(ValueError, match="Disconnected"):
        get_tetrahedral_incidence(vertices, [[0, 1, 2, 3], [0, 6, 7, 8]])


def kuhn_grid(side, omit=None):
    """把单位立方体按三个坐标轴的排列一致地分为六个四面体。"""
    vertices = np.indices((side + 1,) * 3).reshape(3, -1).T
    ids = {tuple(v): row for row, v in enumerate(vertices)}
    cells = []
    unit = np.eye(3, dtype=int)
    for base in np.indices((side,) * 3).reshape(3, -1).T:
        if tuple(base) == omit:
            continue
        for order in permutations(range(3)):
            cells.append([ids[tuple(base)], ids[tuple(base + unit[order[0]])],
                          ids[tuple(base + unit[order[0]] + unit[order[1]])], ids[tuple(base + 1)]])
    return vertices, np.asarray(cells)


def test_grid_with_cavity():
    """网格内部空腔壁应朝空腔而不是被补掉。"""
    vertices, cells = kuhn_grid(3, (1, 1, 1))
    faces, owners, *_ = verify(vertices, cells)
    exterior = vertices[faces[owners[:, 1] < 0]]
    assert len(exterior) == 120
    cavity = exterior[((exterior >= 1) & (exterior <= 2)).all(axis=(1, 2))]
    assert len(cavity) == 12
    a, b, c = cavity.transpose(1, 0, 2)
    normals = np.cross(b - a, c - a)
    assert np.all(np.einsum("ij,ij->i", normals, 1.5 - a) > 0)


def test_exact_orientation_at_extreme_scale():
    """float 体积下溢或上溢不误判非零四面体。"""
    for scale in (np.nextafter(0.0, 1.0), 1e300):
        vertices = np.vstack([[0, 0, 0], np.eye(3) * scale])
        faces, owners, *_ = get_tetrahedral_incidence(vertices, [[0, 1, 2, 3]])
        assert len(faces) == 4 and (owners[:, 1] == -1).all()
