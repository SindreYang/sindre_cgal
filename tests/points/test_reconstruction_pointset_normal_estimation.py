from pathlib import Path

import numpy as np
import pytest

from compas.geometry import Pointcloud
from compas.geometry import Line
from sindre_cgal.reconstruction import pointset_normal_estimation
from sindre_cgal.reconstruction import pointset_reduction


def reconstruction_pointset_normal_estimation():
    FILE = Path(__file__).resolve().parents[2] / "data" / "box.ply"

    cloud = Pointcloud.from_ply(FILE)
    reduced_cloud = Pointcloud(pointset_reduction(cloud, 1000))
    points, vectors = pointset_normal_estimation(reduced_cloud, 16, True)

    lines = []
    line_scale = 1000

    for p, v in zip(points, vectors):
        line = Line(
            [p[0], p[1], p[2]],
            [
                p[0] + v[0] * line_scale,
                p[1] + v[1] * line_scale,
                p[2] + v[2] * line_scale,
            ],
        )
        lines.append(line)

    assert len(lines) == len(points)


@pytest.mark.parametrize("neighbors", [0, 2, 16])
def test_normal_estimation_legal_neighbor_modes(neighbors):
    if neighbors == 2:
        points = np.asarray([[0.0, 0, 0], [1.0, 0, 0], [0.0, 1, 0]])
    else:
        points = np.asarray([[x, y, 0.0] for x in range(3) for y in range(3)])
    output, normals = pointset_normal_estimation(points, neighbors)
    assert output.shape == normals.shape == points.shape
    assert np.isfinite(normals).all()
    np.testing.assert_allclose(np.abs(normals[:, 2]), 1.0, atol=1e-12)


@pytest.mark.parametrize("neighbors", [-1, 1])
def test_normal_estimation_rejects_invalid_neighbors(neighbors):
    with pytest.raises(ValueError, match="neighbors"):
        pointset_normal_estimation([[0, 0, 0], [1, 0, 0], [0, 1, 0]], neighbors)


def test_normal_estimation_rejects_too_few_points():
    with pytest.raises(ValueError, match="N >= 3"):
        pointset_normal_estimation([[0, 0, 0], [1, 0, 0]])
