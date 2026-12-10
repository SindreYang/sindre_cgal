"""验证原生三维包围盒的邻接、体积与点包含。"""
from itertools import product

import numpy as np
import pytest

from compas_cgal.geometry_primitives import get_oriented_bounding_box


def volume_and_contains(box, points):
    vectors = box[[1, 3, 5]] - box[0]
    params = np.linalg.solve(vectors.T, (points - box[0]).T)
    assert np.min(params) >= -1e-8
    assert np.max(params) <= 1 + 1e-8
    return abs(np.linalg.det(vectors))


def test_rotated_box():
    extents = np.array([[0., 4.], [0., 2.], [0., 1.]])
    local = np.array(list(product(*extents)))
    # 旋转与整体平移后，保持预期盒体积。
    q, _ = np.linalg.qr(np.random.default_rng(357).normal(size=(3, 3)))
    world = local @ q + [31, 12, -8]
    points = np.vstack([world, world.mean(axis=0), world[:2]])
    box = get_oriented_bounding_box(points)
    assert box.shape == (8, 3)
    assert volume_and_contains(box, points) == pytest.approx(8.0, rel=1e-4)
    np.testing.assert_allclose(box, get_oriented_bounding_box(points), rtol=1e-11, atol=1e-11)


def test_axis_aligned_box():
    pts = np.array(list(product([-1, 1], [1, 3], [-3, 3])))
    assert volume_and_contains(get_oriented_bounding_box(pts), pts) == pytest.approx(24, rel=1e-4)


@pytest.mark.parametrize("points", [
    [[0,0,0], [1,0,0], [0,1,0]],
    [[0,0,0], [1,0,0], [0,1,0], [1,1,0]],
    [[0,0,0], [1,0,0], [0,1,0], [1,1,np.nan]],
])
def test_rejects_invalid_inputs(points):
    with pytest.raises(ValueError):
        get_oriented_bounding_box(points)
