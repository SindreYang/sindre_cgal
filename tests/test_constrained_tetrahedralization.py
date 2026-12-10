"""闭合 PLC 共形约束剖分：约束面追溯、凸包外部与输入校验。"""

from collections import Counter
from itertools import combinations

import numpy as np
import pytest

from compas_cgal.constrained_tetrahedralization import get_constrained_tetrahedralization


def _l_prism():
    base = np.array([[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0], [1.0, 2.0], [0.0, 2.0]], dtype=float)
    v = np.column_stack((np.tile(base, (2, 1)), np.repeat([0.0, 1.0], 6)))
    low = [(0, i + 1, i) for i in range(1, 5)]
    high = [(6, i + 6, i + 7) for i in range(1, 5)]
    sides = [tri for i, j in zip(range(6), (1, 2, 3, 4, 5, 0)) for tri in ((i, j, j + 6), (i, j + 6, i + 6))]
    return v, np.array(low + high + sides)


@pytest.fixture
def tetra():
    v = np.array([[0.0, 0, 0], [1.0, 0, 0], [0.0, 1, 0], [0.0, 0, 1]])
    f = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    return v, f


def _check(mesh, result):
    x, faces = mesh
    v, cells, inside, constrained, source, original = result
    assert inside.shape == (len(cells),) and inside.dtype == bool
    assert v.dtype == np.float64 and cells.dtype == constrained.dtype == np.int32
    assert np.isfinite(v).all() and len(cells) > 0 and inside.any()
    assert set(cells.flatten()) == set(range(len(v)))
    np.testing.assert_array_equal(np.sort(original[original >= 0]), np.arange(len(x)))
    np.testing.assert_array_equal(v[original >= 0], x[original[original >= 0]])
    assert constrained.shape == (len(source), 3) and set(source) == set(range(len(faces)))

    occurrence = Counter()
    witness = {}
    for c in cells[inside]:
        for facet in combinations(c, 3):
            face = tuple(sorted(facet))
            witness[face] = next(i for i in c if i not in face)
            occurrence[face] += 1
    assert set(occurrence.values()) <= {1, 2}
    keys = [tuple(sorted(row)) for row in constrained]
    assert len(set(keys)) == len(keys)
    assert set(keys) == {f for f, n in occurrence.items() if n == 1}
    p = v[constrained]
    a = v[[witness[k] for k in keys]]
    cross = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    assert np.all(np.einsum("ij,ij->i", cross, a - p[:, 0]) < 0)
    for i, tri in enumerate(x[faces]):
        u, w = tri[1] - tri[0], tri[2] - tri[0]
        selected = p[source == i]
        mapped_cross = cross[source == i]
        orig_cross = np.cross(u, w)
        assert np.all(mapped_cross @ orig_cross > 0)
        np.testing.assert_allclose(mapped_cross.sum(0), orig_cross, rtol=2e-10, atol=2e-10)
        rhs = (selected - tri[0]).reshape(-1, 3).T
        bary_coordinates = np.linalg.lstsq(np.column_stack([u, w]), rhs, rcond=None)[0]
        assert np.all(bary_coordinates >= -2e-10) and np.all(bary_coordinates.sum(0) <= 1 + 2e-10)
        np.testing.assert_allclose(np.column_stack([u, w]) @ bary_coordinates, rhs, atol=2e-10, rtol=2e-10)
    d = v[cells]
    dv = np.linalg.det(d[:, 1:] - d[:, :1]) / 6
    assert np.all(dv > 0)
    return dv


def test_analytic_tetrahedron_boundary_and_volume(tetra):
    keep = [a.copy() for a in tetra]
    result = get_constrained_tetrahedralization(tetra)
    v = _check(tetra, result)
    assert result[2].all()
    assert v.sum() == pytest.approx(1 / 6, abs=1e-12)
    for a, b in zip(tetra, keep):
        np.testing.assert_array_equal(a, b)


def test_concave_shell_has_finite_exterior_cells():
    shell = _l_prism()
    result = get_constrained_tetrahedralization(shell)
    dv = _check(shell, result)
    inside = result[2]
    assert np.count_nonzero(~inside) > 0
    assert dv[inside].sum() == pytest.approx(3)
    assert dv[~inside].sum() == pytest.approx(0.5)


def test_distorted_prism_steiner_provenance():
    v, f = _l_prism()
    transformed = v @ np.diag([3.0, 0.5, 0.25])
    result = get_constrained_tetrahedralization((transformed, f))
    dv = _check((transformed, f), result)
    assert np.count_nonzero(result[-1] == -1) > 0
    assert dv[result[2]].sum() == pytest.approx(1.125)


@pytest.mark.parametrize(
    "case, msg",
    [
        ("empty", "nonempty"),
        ("open", "closed"),
        ("inward", "outward"),
        ("invalid_index", "range"),
        ("floating_face", "integer"),
        ("nonfinite", "finite"),
        ("degenerate", "Degenerate"),
        ("isolated", "Isolated"),
        ("two_shells", "one connected"),
    ],
)
def test_invalid_shell(tetra, case, msg):
    v, f = tetra
    if case == "empty":
        v, f = v[:0], f[:0]
    if case == "open":
        v = np.vstack([v, [[0, 0, -1]]])
        f = np.vstack([f[:3], [[1, 2, 4]]])
    if case == "inward":
        f = f[:, ::-1]
    if case == "invalid_index":
        f[0, 0] = 30
    if case == "floating_face":
        f = f.astype(float)
    if case == "nonfinite":
        v[0, 0] = np.inf
    if case == "degenerate":
        f[0, 0] = f[0, 1]
    if case == "isolated":
        v = np.vstack([v, [[5, 5, 5]]])
    if case == "two_shells":
        v, f = np.vstack([v, v + 3]), np.vstack([f, f + 4])
    with pytest.raises(ValueError, match=msg):
        get_constrained_tetrahedralization((v, f))


def test_self_intersecting_shell_rejected():
    v = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1.0]])
    f = np.array([(a, b, 4) for a, b in zip(range(4), (1, 2, 3, 0))] + [(b, a, 5) for a, b in zip(range(4), (1, 2, 3, 0))])
    with pytest.raises(ValueError, match="intersects itself"):
        get_constrained_tetrahedralization((v, f))
