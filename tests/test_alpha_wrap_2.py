"""覆盖 CGAL 二维点集、汤与显式空腔重建。"""
import numpy as np
import pytest

from compas_cgal.alpha_wrapping import alpha_wrap_2d


def _signed_area(ring):
    x, y = ring.T
    return (np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))) / 2


def _in_ring(ring, point):
    x, y = ring.T
    xx, yy = np.roll(x, -1), np.roll(y, -1)
    cross = (y > point[1]) != (yy > point[1])
    x, y, xx, yy = x[cross], y[cross], xx[cross], yy[cross]
    cut = x + (point[1] - y) * (xx - x) / (yy - y)
    return np.count_nonzero(cut > point[0]) % 2 == 1


def _contains(regions, point):
    return any(
        _in_ring(shell, point) and not any(_in_ring(h, point) for h in holes)
        for shell, *holes in regions
    )


def _check_rings(regions):
    assert regions
    for shell, *holes in regions:
        assert _signed_area(shell) > 0
        assert all(_signed_area(hole) < 0 for hole in holes)
        for ring in [shell, *holes]:
            assert ring.ndim == 2 and ring.shape[1] == 2 and len(ring) >= 3
            assert ring.dtype == np.float64 and np.isfinite(ring).all()
            assert not np.equal(ring[0], ring[-1]).all()


def _square_segments(center=(0.,0.), radius=2.):
    square = np.array([[-1,-1],[1,-1],[1,1],[-1,1]], dtype=float) * radius + center
    return np.stack((square, np.roll(square, -1, axis=0)), axis=1)


def test_point_clusters_separate_and_inputs_unchanged():
    q = np.array([[0.,0.],[.2,.0],[.2,.2],[0,.2]])
    points = np.concatenate([q, q + 6, q[1:2]])
    original = points.copy()
    regions = alpha_wrap_2d(points, alpha=.45, offset=.06)
    _check_rings(regions)
    assert len(regions) == 2
    assert all(_contains(regions, p) for p in points)
    assert not _contains(regions, [3.,3.])
    np.testing.assert_array_equal(points, original)


def test_single_point_and_collinear_points():
    for points in ([[10, -1]], [[0, 0], [0.2, 0.], [0.4, 0.]]):
        regions = alpha_wrap_2d(points, alpha=.35, offset=.08)
        _check_rings(regions)
        assert all(_contains(regions, p) for p in points)


def test_crossing_segment_soup_strictly_contains_samples():
    segments = np.array([[[-1., -1.], [1., 1.]], [[1., -1.], [-1., 1.]]])
    regions = alpha_wrap_2d(segments, alpha=.22, offset=.035)
    _check_rings(regions)
    for t in np.linspace(0, 1, 100):
        assert all(_contains(regions, p) for p in (1-t)*segments[:,0] + t*segments[:,1])


def test_triangle_soup_wraps_interior_and_edges():
    triangles = np.array([[[0,0],[1.5,0],[1,1]], [[.7,.2],[2,.6],[.6,1.4]]])
    regions = alpha_wrap_2d(triangles, alpha=.35, offset=.03)
    _check_rings(regions)
    for triangle in triangles:
        for a in np.linspace(0,1,11):
            for b in np.linspace(0,1-a,9):
                assert _contains(regions, a*triangle[0] + b*triangle[1] + (1-a-b)*triangle[2])


def test_explicit_seed_preserves_square_hole():
    square = _square_segments()
    regions = alpha_wrap_2d(square, alpha=.27, offset=.055, cavity_points=[[0,0]])
    _check_rings(regions)
    assert len(regions)==1 and len(regions[0])==2
    assert not _contains(regions,[0,0])
    assert _contains(regions,[0,2])
    assert not _contains(regions,[2.3,0])


def test_rejects_unavailable_cavity():
    square = _square_segments()
    with pytest.raises(RuntimeError, match="cavity"):
        alpha_wrap_2d(square, alpha=.27, offset=.055, cavity_points=[[0,2]])


@pytest.mark.parametrize("data, message", [
    ([], "Expected nonempty"),
    (np.empty((0,2)), "Expected nonempty"),
    (np.ones((4,3)), "Expected nonempty"),
    ([[0, np.nan]], "finite 2D"),
    ([[[1,2],[1,2]]], "Zero-length segment"),
    ([[[1,0],[1,2],[1,4]]], "Degenerate triangle"),
])
def test_invalid_primitive(data, message):
    with pytest.raises(ValueError, match=message):
        alpha_wrap_2d(data, alpha=1, offset=.1)


@pytest.mark.parametrize("alpha, offset", [(0, 1), (-1, 1), (1, 0), (1, np.inf), (np.nan, 1)])
def test_invalid_lengths(alpha, offset):
    with pytest.raises(ValueError, match="finite positive"):
        alpha_wrap_2d([[0,0]], alpha=alpha, offset=offset)


@pytest.mark.parametrize("coords, alpha, offset, message", [
    ([[0,0]], 1e-200, .1, "squared-length range"),
    ([[1e155,0]], 1, .1, "numerically compatible"),
    ([[1e18,0]], .5, .1, "numerically compatible"),
])
def test_numerically_unsafe_scale(coords, alpha, offset, message):
    with pytest.raises(ValueError, match=message):
        alpha_wrap_2d(coords, alpha=alpha, offset=offset)


@pytest.mark.parametrize("cavity", [[0,1], [[0,np.inf]], [[1,2,3]]])
def test_invalid_cavity_points(cavity):
    with pytest.raises(ValueError, match="cavity points"):
        alpha_wrap_2d([[0,0]], alpha=.35, offset=.08, cavity_points=cavity)
