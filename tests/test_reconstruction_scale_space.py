"""测试尺度空间重建的行号、去噪、边长控制与失败语义。"""
from pathlib import Path

import numpy as np
import pytest

from sindre_cgal.reconstruction import scale_space_surface_reconstruction


def grid(noisy=False):
    x, y = np.meshgrid(np.arange(9.0), np.arange(8.0))
    z = 0.12 * (-1.0) ** (x + y) if noisy else np.zeros_like(x)
    return np.column_stack((x.ravel(), y.ravel(), z.ravel()))


def test_planar_sampling_returns_original_row_indices():
    points = grid()
    smoothed, faces = scale_space_surface_reconstruction(points)
    assert smoothed.shape == points.shape
    assert smoothed.dtype == np.float64 and faces.dtype == np.int32
    assert np.allclose(smoothed, points)
    assert faces.shape[1] == 3 and len(faces) > 0
    assert np.min(faces) >= 0 and np.max(faces) < len(points)
    tri = smoothed[faces]
    assert np.all(np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1) > 0)


def test_weighted_pca_reduces_known_surface_noise_without_overwriting_source():
    points = grid(noisy=True)
    before = points.copy()
    smoothed, faces = scale_space_surface_reconstruction(points, smoothing_radius=2.6, iterations=2)
    assert np.array_equal(points, before)
    assert np.std(smoothed[:, 2]) < np.std(before[:, 2]) / 2
    assert np.linalg.norm(smoothed[:, :2] - points[:, :2], axis=1).max() < 0.1
    assert np.isfinite(points[faces]).all()


def test_edge_length_bound_on_smoothed_mesh():
    smoothed, faces = scale_space_surface_reconstruction(grid(), max_edge_length=1.5)
    triangles = smoothed[faces]
    assert np.max(np.linalg.norm(triangles - np.roll(triangles, 1, axis=1), axis=2)) <= 1.5


def test_edge_length_bound_that_excludes_all_triangles_fails():
    with pytest.raises(RuntimeError, match="no triangles"):
        scale_space_surface_reconstruction(grid(), max_edge_length=0.25)


@pytest.mark.parametrize("points", [
    np.empty((0, 3)),
    np.zeros((4, 2)),
    [[0, 0, 0], [1, 0, 0], [1, 0, 0], [0, 1, 0]],
    [[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]],
    [[0, 0, 0], [1, 0, 0], [0, 1, 0], [np.inf, 0, 0]],
])
def test_rejects_invalid_point_data(points):
    with pytest.raises(ValueError):
        scale_space_surface_reconstruction(points)


@pytest.mark.parametrize("kwargs", [
    {"iterations": 0}, {"iterations": 1.5}, {"iterations": True},
    {"smoothing_radius": 0}, {"smoothing_radius": np.inf}, {"smoothing_radius": 1e-250},
    {"max_edge_length": -1}, {"radius_ratio_bound": np.nan}, {"beta": np.pi / 2},
])
def test_rejects_invalid_controls(kwargs):
    with pytest.raises((TypeError, ValueError)):
        scale_space_surface_reconstruction(grid(), **kwargs)


def test_bunny_scan_reconstruction():
    # 复用仓库已有扫描的顶点，忽略原始面及非坐标属性。
    path = Path(__file__).resolve().parents[1] / "data" / "Bunny.ply"
    with path.open(encoding="ascii") as stream:
        for line in stream:
            if line.startswith("element vertex "):
                nvertices = int(line.split()[-1])
            if line.strip() == "end_header":
                break
        xyz = np.loadtxt(stream, max_rows=nvertices, usecols=(0, 1, 2))
    samples = np.random.default_rng(2026).choice(len(xyz), size=2500, replace=False)
    points = xyz[np.sort(samples)]
    _, indices = np.unique(points, axis=0, return_index=True)
    points = points[np.sort(indices)]
    smoothed, faces = scale_space_surface_reconstruction(points)
    assert smoothed.shape == points.shape and np.isfinite(smoothed).all()
    assert len(np.unique(faces)) > len(points) // 2
    assert np.linalg.norm(smoothed - points, axis=1).max() < 0.2 * np.max(np.ptp(points, axis=0))
