"""固定 Alpha 的有权、无权、状态化增删与普通 Alpha 对照。"""

import numpy as np
import pytest

from sindre_cgal.alpha_shape import AlphaShape3D
from sindre_cgal.fixed_alpha_shape import FixedAlphaShape3D

TET = np.vstack((np.zeros(3), np.eye(3)))


def _geometry(result):
    return [set(map(tuple, np.sort(x, axis=1))) if x.ndim == 2 else set(x.tolist()) for x in result]


@pytest.mark.parametrize("weights", [None, [-1, -1, -1, -1]])
def test_fixed_native_paths_match_variable_alpha_at_analytic_tetrahedron(weights):
    shift = 0 if weights is None else 1
    for alpha in [0.25 + shift, 0.55 + shift, 0.75 + shift]:
        fixed = FixedAlphaShape3D(TET, alpha, weights=weights)
        variable = AlphaShape3D(TET, weights=weights)
        assert fixed.alpha == alpha
        assert _geometry(fixed.get_shape(regularized=False)) == _geometry(variable.get_shape(alpha, regularized=False))


@pytest.mark.parametrize("alpha, expected_volume_cells", [
    (3 / 4, 0),
    (np.nextafter(57 / 64, 0), 0),
    (57 / 64, 3),
    (363 / 64, 4),
])
def test_native_fixed_insert_remove_and_recover_initial_topology(alpha, expected_volume_cells):
    # 进点后，含原点的三个四面体外接球中心各是 (1/2,1/2,-5/8) 的排列，
    # 其余四面体中心为 (13/8,13/8,13/8)；平方半径依次是 57/64、363/64。
    inside = [1 / 4, 1 / 4, 1 / 4]
    shape = FixedAlphaShape3D(TET, alpha)
    expected = _geometry(AlphaShape3D(TET).get_shape(alpha))
    assert _geometry(shape.get_shape()) == expected
    idx = shape.insert(inside)
    assert idx == 4
    result = shape.get_shape()
    assert len(result[0]) == expected_volume_cells
    assert all(idx in cell for cell in result[0])
    assert _geometry(result) == _geometry(AlphaShape3D(np.vstack((TET, inside))).get_shape(alpha))
    shape.remove(idx)
    assert _geometry(shape.get_shape()) == expected
    assert shape.insert(inside) == 5
    with pytest.raises(ValueError, match="finite weight"):
        shape.insert([0.3, 0.3, 0.3], weight=1)


def test_unweighted_rank_drop_returns_empty_then_native_insert_restores_dimension():
    shape = FixedAlphaShape3D(TET, 3 / 4)
    shape.remove(3)
    assert all(len(block) == 0 for block in shape.get_shape(regularized=False))
    assert shape.insert(TET[3]) == 4
    cells, boundary, *_ = shape.get_shape()
    assert cells.shape == (1, 4) and set(cells[0]) == {0, 1, 2, 4}
    assert boundary.shape == (4, 3)


def test_native_weighted_hidden_site_is_not_silently_dropped():
    shape = FixedAlphaShape3D(TET, 0.75, weights=np.zeros(4))
    idx = shape.insert([0.1, 0.1, 0.1], weight=-100)
    assert shape.get_hidden_vertices().tolist() == [idx]
    with pytest.raises(ValueError, match="dimension"):
        shape.remove(0)
    assert shape.get_hidden_vertices().tolist() == [idx]
    with pytest.raises(ValueError, match="non-visible"):
        shape.remove(idx)
