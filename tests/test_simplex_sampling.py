"""CGAL 采样的来源、概率、可复现性及无效几何回归。"""

import numpy as np
import pytest

from compas_cgal.simplex_sampling import sample_tetrahedral_mesh
from compas_cgal.simplex_sampling import sample_triangle_mesh


TRIANGLE = np.array([[0, 0], [1, 0], [0, 1]], dtype=float)
TETRA = np.vstack((np.zeros((1, 3)), np.eye(3)))
FACE = np.array([[0, 1, 2]], dtype=np.int32)
CELL = np.array([[0, 1, 2, 3]], dtype=np.int32)


@pytest.mark.parametrize("dim", [2, 3])
def test_area_weight_and_original_face_id(dim):
    vertices = np.vstack((TRIANGLE, TRIANGLE * 2 + [7, 4]))
    if dim == 3:
        # 倾斜平面加同一比例的伸缩，非 XY 面也需要按实际面积加权。
        vertices = np.column_stack((vertices, vertices[:, 0] + vertices[:, 1]))
    faces = np.array([[5, 4, 3], [0, 1, 2]], dtype=np.uint64)
    points, owners = sample_triangle_mesh(vertices, faces, 18000, seed=13)
    assert points.shape == (18000, dim)
    assert points.dtype == np.float64 and owners.dtype == np.int32
    assert np.mean(owners == 0) == pytest.approx(0.8, abs=0.012)
    for face, offset, scale in [(0, [7, 4], 2), (1, [0, 0], 1)]:
        sub = points[owners == face]
        local = (sub[:, :2] - offset) / scale
        assert np.all(local >= -1e-14) and np.all(local.sum(1) <= 1 + 1e-14)
        np.testing.assert_allclose(local.mean(0), 1/3, atol=0.018)
        if dim == 3:
            np.testing.assert_allclose(sub[:, 2], sub[:, 0]+sub[:, 1], atol=1e-14)


def test_volume_weight_and_cell_provenance():
    vertices = np.vstack((TETRA, 2*TETRA + [4, 6, 8]))
    cells = np.array([[0, 1, 2, 3], [7, 6, 4, 5]], dtype=np.int64)
    points, ids = sample_tetrahedral_mesh(vertices, cells, 24000, seed=98)
    assert np.mean(ids == 0) == pytest.approx(1/9, abs=0.012)
    for i, offset, scale in [(0, [0, 0, 0], 1), (1, [4, 6, 8], 2)]:
        local = (points[ids == i] - offset) / scale
        assert np.all(local >= -1e-14) and np.all(local.sum(1) <= 1 + 1e-14)
        np.testing.assert_allclose(local.mean(0), 0.25, atol=0.018)


def test_reproducibility_prefix_and_unmodified_input():
    points = TRIANGLE.copy()
    points.setflags(write=False)
    a = sample_triangle_mesh(points, FACE, 512, seed=89)
    b = sample_triangle_mesh(points, FACE, 512, seed=89)
    c = sample_triangle_mesh(points, FACE, 512, seed=90)
    prefix = sample_triangle_mesh(points, FACE, 300, seed=89)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    assert np.array_equal(a[0][:300], prefix[0]) and np.array_equal(a[1][:300], prefix[1])
    assert not np.array_equal(a[0], c[0])
    assert np.array_equal(points, TRIANGLE)


def test_tiny_scale_equal_measure_does_not_underflow():
    vertices = TRIANGLE * 1e-200
    sampled, ids = sample_triangle_mesh(vertices, FACE, 300, seed=45)
    assert np.all(ids == 0) and np.all(np.isfinite(sampled))
    assert np.all(sampled >= 0) and np.all(sampled.sum(1) <= 1e-200)
    tet, _ = sample_tetrahedral_mesh(TETRA * 1e-200, CELL, 300, seed=45)
    assert np.all(np.isfinite(tet)) and np.all(tet.sum(1) <= 1e-200)


def test_extreme_coordinates_do_not_overflow():
    top = np.finfo(float).max
    vertices = np.array([[-top, -top], [top, -top], [-top, top]])
    sampled, ids = sample_triangle_mesh(vertices, FACE, 1000, seed=43)
    assert np.all(np.isfinite(sampled)) and np.all(ids == 0)
    assert np.all((sampled >= -top) & (sampled <= top))
    assert np.all((sampled/top).sum(axis=1) <= 1e-14)


def test_empty_and_degenerate():
    p, owners = sample_tetrahedral_mesh(np.empty((0, 3)), np.empty((0, 4), dtype=int), 0)
    assert p.shape == (0, 3) and owners.shape == (0,)
    with pytest.raises(ValueError, match="empty"):
        sample_triangle_mesh(TRIANGLE, np.empty((0, 3), dtype=int), 1)
    with pytest.raises(ValueError, match="Degenerate simplex at row 1"):
        sample_triangle_mesh(TRIANGLE, [[0, 1, 2], [1, 1, 2]], 10)
    with pytest.raises(ValueError, match="Degenerate"):
        sample_tetrahedral_mesh(np.vstack((TRIANGLE.T, [1, 1, 1])).T,
                                [[0, 1, 2, 1]], 10)


@pytest.mark.parametrize("index", [[[0., 1., 2.]], [[0, 1, -1]], [[0, 1, 3]],
                                  [[0, 1, 2, 0]], np.array([[0, 1, 2**63]], dtype=np.uint64)])
def test_bad_indices(index):
    with pytest.raises(ValueError):
        sample_triangle_mesh(TRIANGLE, index, 3)


@pytest.mark.parametrize("n,seed", [(-1, 0), (2**31, 0), (3, -1), (3, 2**32),
                                    (True, 0), (3, False), (1.4, 0)])
def test_bad_random_parameters(n, seed):
    with pytest.raises((TypeError, ValueError)):
        sample_triangle_mesh(TRIANGLE, FACE, n, seed=seed)


def test_nonfinite_and_unrepresentable_relative_area():
    v = np.vstack((TRIANGLE, TRIANGLE*1e150 + [3e150, 4e150]))
    with pytest.raises(ValueError, match="Relative simplex measure"):
        sample_triangle_mesh(v, [[0, 1, 2], [3, 4, 5]], 1)
    v[2, 1] = np.nan
    with pytest.raises(ValueError, match="coordinates"):
        sample_triangle_mesh(v, FACE, 1)
