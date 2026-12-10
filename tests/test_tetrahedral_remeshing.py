"""四面体重网格的标签、拓扑、边界和异常回归。"""

from collections import defaultdict
from itertools import combinations
from itertools import permutations
from itertools import product

import numpy as np
import pytest

from compas_cgal.tetrahedral_remeshing import remesh_tetrahedra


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
