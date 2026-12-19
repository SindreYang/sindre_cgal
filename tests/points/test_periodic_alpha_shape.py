"""真实周期 Alpha 的跨缝拓扑、全域覆盖、有权路径和域校验。"""

import numpy as np
import pytest

from sindre_cgal.periodic_alpha_shape import PeriodicAlphaShape2D, PeriodicAlphaShape3D


def test_native_2d_periodic_alpha_full_torus_and_scale():
    points = np.random.default_rng(7).uniform(0.01, 0.99, (20, 2))
    shape = PeriodicAlphaShape2D(points)
    whole = shape.get_shape(2)
    ids, offsets = whole.faces
    assert len(ids) == 2 * len(points)
    assert offsets.shape == (len(ids), 3, 2) and np.any(offsets)
    assert len(whole.boundary[0]) == 0
    v = points[ids] + offsets
    area = 0.5 * np.abs(np.linalg.det(v[:, 1:] - v[:, :1])).sum()
    assert area == pytest.approx(1)
    shift = np.array([2.0, -4.0])
    large = PeriodicAlphaShape2D(points * 4 + shift, period=4, origin=shift)
    np.testing.assert_allclose(large.get_critical_alphas(), 16 * shape.get_critical_alphas())
    with pytest.raises(ValueError, match="half-open"):
        PeriodicAlphaShape2D([[1, 0], [0.1, 0.1]])


@pytest.mark.parametrize("weighted", [False, True])
def test_native_3d_periodic_alpha_covers_unit_volume(weighted):
    points = np.random.default_rng(17).uniform(0.01, 0.99, (36, 3))
    weights = np.linspace(0, 0.0001, len(points)) if weighted else None
    shape = PeriodicAlphaShape3D(points, weights=weights)
    whole = shape.get_shape(2)
    ids, offsets = whole.cells
    assert len(ids) > len(points)
    assert offsets.shape == (len(ids), 4, 3) and np.any(offsets)
    assert len(whole.boundary[0]) == 0
    v = points[ids] + offsets
    volumes = np.linalg.det(v[:, 1:] - v[:, :1]) / 6
    assert np.all(volumes > 0)
    assert volumes.sum() == pytest.approx(1)
    low = shape.get_shape(0, regularized=False)
    assert len(low.cells[0]) <= len(ids)
    assert len(shape.get_critical_alphas()) > 0


def test_periodic_weight_preserves_native_bound():
    points = [[0.1, 0.2, 0.3], [0.4, 0.2, 0.4], [0.2, 0.4, 0.4], [0.2, 0.4, 0.6]]
    with pytest.raises(ValueError, match="period"):
        PeriodicAlphaShape3D(points, weights=[0, 0, 0, 1 / 64])
