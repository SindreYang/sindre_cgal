"""CGAL 点集 Alpha Wrap 的公开接口回归。"""
import numpy as np
import pytest

from compas_cgal.repair import alpha_wrap_points, has_self_intersections


def test_alpha_wrap_points_contains_input():
    """检查输出封闭、没有自相交并包住每个输入点。"""
    points = np.array([[x, y, z] for x in (0., 1.) for y in (0., 1.) for z in (0., 1.)])
    original = points.copy()
    vertices, faces = alpha_wrap_points(points, alpha=0.4, offset=0.06)
    np.testing.assert_array_equal(points, original)
    assert len(faces) > 0 and np.isfinite(vertices).all()
    assert faces.min() >= 0 and faces.max() < len(vertices)
    assert not has_self_intersections(vertices, faces)
    edges = np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    assert np.all(counts == 2)
    for point in points:
        a, b, c = (vertices[faces] - point).transpose(1, 0, 2)
        na, nb, nc = (np.linalg.norm(v, axis=1) for v in (a, b, c))
        dot = lambda x, y: np.einsum("ij,ij->i", x, y)  # noqa: E731
        num = dot(a, np.cross(b, c))
        den = na * nb * nc + dot(a, b) * nc + dot(a, c) * nb + dot(b, c) * na
        assert abs(2 * np.arctan2(num, den).sum()) == pytest.approx(4 * np.pi, abs=1e-6)


@pytest.mark.parametrize("points", [np.empty((0, 3)), [[0., 1.]], [[0., np.inf, 0.]]])
def test_alpha_wrap_points_invalid_points(points):
    with pytest.raises(ValueError, match="points"):
        alpha_wrap_points(points, alpha=0.4, offset=0.06)


@pytest.mark.parametrize("alpha, offset", [(0., 0.06), (0.4, -0.06), (np.nan, 0.06)])
def test_alpha_wrap_points_invalid_lengths(alpha, offset):
    with pytest.raises(ValueError, match="positive finite"):
        alpha_wrap_points(np.eye(3), alpha=alpha, offset=offset)
