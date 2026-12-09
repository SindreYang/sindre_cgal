"""验证保边上采样只增加点，并检查数量、原行号及法线契约。"""
import numpy as np
import pytest

from compas_cgal.reconstruction import pointset_edge_aware_upsampling


def plane():
    x, y = np.meshgrid(np.arange(9.0), np.arange(8.0))
    xy = np.column_stack((x.ravel(), y.ravel()))
    xy += np.random.default_rng(31).uniform(-0.05, 0.05, size=xy.shape)
    return np.column_stack((xy, np.zeros(len(xy)))), np.tile([0., 0., 4.], (len(xy), 1))


def test_edge_upsampling_adds_samples_on_plane_without_changing_input():
    p, n = plane()
    original_p, original_n = p.copy(), n.copy()
    q, m = pointset_edge_aware_upsampling(p, n, target_count=120)
    assert q.dtype == m.dtype == np.float64
    assert q.shape == m.shape == (120, 3)
    np.testing.assert_array_equal(q[:len(p)], p)
    np.testing.assert_allclose(q[:, 2], 0)
    np.testing.assert_allclose(m, np.tile([0., 0., 1.], (120, 1)))
    assert len(np.unique(q, axis=0)) == len(q)
    np.testing.assert_array_equal(p, original_p)
    np.testing.assert_array_equal(n, original_n)


def test_equal_target_preserves_points_and_normalizes_original_rows():
    p, n = plane()
    n[0, 2] = 1e280
    n[1, 2] = 1e-280
    q, m = pointset_edge_aware_upsampling(p, n, target_count=len(p))
    np.testing.assert_array_equal(p, q)
    np.testing.assert_allclose(np.linalg.norm(m, axis=1), 1)
    assert not np.shares_memory(p, q)


@pytest.mark.parametrize("angle,sensitivity", [(0, 0), (90, 1)])
def test_edge_parameter_endpoints_are_accepted(angle, sensitivity):
    p, n = plane()
    q, m = pointset_edge_aware_upsampling(p, n, target_count=80, neighbor_radius=4.0,
                                        sharpness_angle=angle, edge_sensitivity=sensitivity)
    assert q.shape == m.shape == (80, 3)
    np.testing.assert_allclose(np.linalg.norm(m, axis=1), 1)


def test_guard_against_outlier_expanding_native_grid():
    p, n = plane()
    # 一个离面点会放大低半径阶段的原生三维网格。
    p[-1, 2] = 20.0
    with pytest.raises(ValueError, match="grid would be too large"):
        pointset_edge_aware_upsampling(p, n, target_count=100, neighbor_radius=1.7)
    q, m = pointset_edge_aware_upsampling(p, n, target_count=100)
    assert q.shape == m.shape == (100, 3)
    np.testing.assert_array_equal(q[:len(p)], p)


@pytest.mark.parametrize("kwargs", [
    {"target_count": 50}, {"target_count": True}, {"target_count": 90.5}, {"target_count": 2**31},
    {"neighbor_radius": 0}, {"neighbor_radius": np.inf}, {"neighbor_radius": 1e-250},
    {"sharpness_angle": -1}, {"sharpness_angle": 91}, {"edge_sensitivity": 1.1},
    {"edge_sensitivity": np.nan},
])
def test_edge_upsampling_rejects_invalid_controls(kwargs):
    p, n = plane()
    with pytest.raises((TypeError, ValueError)):
        pointset_edge_aware_upsampling(p, n, **({"target_count": 100} | kwargs))


@pytest.mark.parametrize("invalid", ["duplicate", "invalid_point", "invalid_normal", "short_normals", "small"])
def test_edge_upsampling_rejects_invalid_input(invalid):
    p, n = plane()
    if invalid == "duplicate":
        p[1] = p[0]
    elif invalid == "invalid_point":
        p[1, 1] = np.nan
    elif invalid == "invalid_normal":
        n[0] = 0
    elif invalid == "short_normals":
        n = n[:-1]
    elif invalid == "small":
        p, n = p[:2], n[:2]
    with pytest.raises(ValueError):
        pointset_edge_aware_upsampling(p, n, target_count=100)
