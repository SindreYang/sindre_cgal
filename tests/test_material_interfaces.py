"""已有材料体网格的界面复形与边分类验算。"""

from collections import Counter, defaultdict
from itertools import combinations, permutations

import numpy as np
import pytest

from compas_cgal.material_interfaces import get_material_interfaces


VERTICES = np.array([[0, 0, -1], [0, 0, 1], [1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]], float)
CELLS = np.array([[0, 1, 2, 3], [0, 1, 3, 4], [0, 1, 4, 5], [0, 1, 5, 2]])


def verify(vertices, cells, labels, material=None):
    """按独立朴素枚举验证面、两侧材料、方向和共边面数。"""
    actual = get_material_interfaces(vertices, cells, labels, material)
    faces, owners, materials, junctions = actual
    assert all(a.dtype == np.int32 for a in actual)
    incident = defaultdict(list)
    for row, tet in enumerate(cells):
        for i in range(4):
            incident[tuple(sorted(np.delete(tet, i)))].append(row)
    expected = []
    edges = Counter()
    for f, rows in sorted(incident.items()):
        a, b = (rows + [-1])[:2]
        x, y = labels[a], 0 if b < 0 else labels[b]
        if x == y or (material is not None and material not in (x, y)):
            continue
        if (y and x > y and material is None) or (material is not None and x != material):
            a, b, x, y = b, a, y, x
        expected.append((f, [a, b], [x, y]))
        edges.update(combinations(f, 2))
    assert len(faces) == len(expected)
    for (f, owner, mats), (ef, eo, em) in zip(zip(faces, owners, materials), expected):
        assert tuple(sorted(f)) == ef
        assert owner.tolist() == eo and mats.tolist() == em
        origin, e1, e2 = vertices[f]
        normal = np.cross(e1 - origin, e2 - origin)
        for side_index, row in enumerate(owner):
            if row < 0:
                continue
            opposite, = set(cells[row]) - set(f)
            sign = np.dot(vertices[opposite] - origin, normal)
            assert sign < 0 if side_index == 0 else sign > 0
    assert junctions.tolist() == [list(e) for e, count in sorted(edges.items()) if count > 2]
    return actual


@pytest.mark.parametrize("labels", [[7, 7, 7, 7], [2, 2, 9, 9], [1, 2, 3, 3], [3, 4, 3, 4], [1, 3, 5, 2147483647]])
@pytest.mark.parametrize("selected", [None, 3])
def test_material_fans(labels, selected):
    """含同材料、材料突变、三域交线和切换材料边界。"""
    verify(VERTICES, CELLS, labels, selected)


def test_local_permutations_and_selected_orientation():
    """原单元槽位交换不改变面顺序和方向；选中域反转共享面。"""
    labels = [12, 12, 7, 7]
    a = verify(VERTICES, CELLS, labels)
    for order in permutations(range(4)):
        b = get_material_interfaces(VERTICES, CELLS[:, order], labels)
        for x, y in zip(a, b):
            np.testing.assert_array_equal(x, y)
    _, _, pairs, junctions = verify(VERTICES, CELLS, labels, 12)
    assert [12, 7] in pairs.tolist() and not len(junctions)


def test_cavity_disjoint_and_unused_coordinates():
    """空腔可用内部材料域表达；支持独立组件和未使用坐标。"""
    vertices = np.array([[0, 0, 0], [6, 0, 0], [0, 6, 0], [0, 0, 6], [1, 1, 1]], float)
    vertices = np.vstack([vertices, vertices[:4] + 10, [90, 90, 90]])
    cells = np.array([[4, *t] for t in combinations(range(4), 3)] + [[5, 6, 7, 8]])
    verify(vertices, cells, [2, 2, 8, 8, 8])


@pytest.mark.parametrize(("cells", "labels", "message"), [
    ([[0, 1, 2, 2]], [1], "Degenerate"),
    ([[0, 1, 2, 3], [3, 2, 1, 0]], [1, 2], "Duplicate"),
    ([[0, 1, 2, 3], [0, 1, 4, 5]], [1, 2], "Nonmanifold"),
    ([[0, 1, 2, 2**32]], [1], "range"),
    ([[0, 1, 2, 3]], [2**32], "int32"),
    ([[0, 1, 2, 3]], [0], "positive"),
    ([[0, 1, 2, 3]], [0.5], "integer material"),
    ([[0, 1, 2, 3]], [1, 2], "one integer"),
])
def test_bad_input(cells, labels, message):
    """非法数据不静默重建或转换。"""
    with pytest.raises(ValueError, match=message):
        get_material_interfaces(VERTICES, cells, labels)


def test_invalid_points_empty_and_absent_material():
    """空数组保持列数；不存在的材料可直接查询。"""
    res = get_material_interfaces(VERTICES, np.zeros((0, 4), int), np.empty(0, dtype=int))
    assert [x.shape for x in res] == [(0, 3), (0, 2), (0, 2), (0, 2)]
    verify(VERTICES, CELLS, [1, 1, 1, 1], 7)
    p = VERTICES.copy()
    p[5] = p[3]
    with pytest.raises(ValueError, match="Coincident"):
        get_material_interfaces(p, CELLS, [1] * 4)
