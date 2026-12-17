"""CGAL Stream_lines_2 原生异构追踪、全局间隔、饱和和安全停止。"""
import numpy as np
import pytest

from sindre_cgal.streamlines import StreamlineStop as Stop
from sindre_cgal.streamlines import place_streamlines, trace_irregular_streamlines, trace_streamlines


def test_native_euler_vector_at_start_is_not_rk_midpoint():
    y, x = np.indices((4, 8))
    field = np.stack([np.ones_like(x), 0.1 * x + 0.3 * y], axis=-1)
    seed = np.array([3., 2.])
    curves, codes = trace_streamlines(field, [seed], step=.5, max_steps=1, direction="forward", integrator="euler")
    expected = seed + .5 * np.array([1., .9]) / np.hypot(1., .9)
    np.testing.assert_allclose(curves[0][-1], expected)
    np.testing.assert_array_equal(codes, [[Stop.NOT_REQUESTED, Stop.STEP_LIMIT]])
    default, _ = trace_streamlines(field, [seed], step=.5, max_steps=1, direction="forward")
    assert np.linalg.norm(default[0][-1] - expected) > 1.e-3


def test_native_irregular_area_barycentric_interpolation():
    sites = [[0, 0], [4, 0], [0, 4]]
    vectors = [[1, 0], [1, 4], [1, 8]]
    seed = np.array([1., 1.])
    curves, codes = trace_irregular_streamlines(
        sites, vectors, [seed], step=.25, max_steps=1, direction="forward", integrator="euler",
    )
    expected = seed + .25 * np.array([1., 3.]) / np.sqrt(10.)
    np.testing.assert_allclose(curves[0], [seed, expected], atol=1e-14)
    np.testing.assert_array_equal(codes, [[Stop.NOT_REQUESTED, Stop.STEP_LIMIT]])


def test_irregular_hull_boundary_empty_duplicates_and_collinearity():
    sites = [[0, 0], [4, 0], [0, 4]]
    vectors = [[1, 0]] * 3
    curves, codes = trace_irregular_streamlines(sites, vectors, [[1, 1]], step=.65)
    np.testing.assert_allclose(curves[0][[0, -1]], [[0., 1.], [3., 1.]], atol=1e-12)
    np.testing.assert_array_equal(codes, [[Stop.BOUNDARY, Stop.BOUNDARY]])
    curves, codes = trace_irregular_streamlines(sites, vectors, np.empty((0, 2)), step=.2)
    assert curves == [] and codes.shape == (0, 2)
    for invalid in ([[0, 0], [0, 0], [4, 4]], [[0, 0], [1, 1], [4, 4]]):
        with pytest.raises(ValueError):
            trace_irregular_streamlines(invalid, vectors, [[.5, .5]], step=.2)
    with pytest.raises(ValueError, match="outside"):
        trace_irregular_streamlines(sites, vectors, [[3, 3]], step=.2)


def test_native_farthest_layout_and_independent_parameters():
    field = np.tile([1., 0.], (17, 17, 1))
    normal = place_streamlines(field, separation=1.5, saturation_ratio=1.6, step=.25)
    assert len(normal) >= 2
    for curve in normal:
        assert len(curve) >= 2 and np.isfinite(curve).all()
        assert ((curve >= 0.) & (curve <= 16.)).all()
        np.testing.assert_allclose(curve[:, 1], curve[0, 1], atol=1e-12)
    levels = {round(curve[0, 1], 8) for curve in normal}
    assert len(levels) >= 2
    assert place_streamlines(field, separation=1.5, saturation_ratio=16., step=.25) == []
    assert place_streamlines(field, separation=9., saturation_ratio=1.6, step=.25) == []


def test_irregular_native_layout_and_limits():
    sites = [[0, 0], [12, 0], [0, 10], [12, 10], [5, 3]]
    vectors = [[3., 0.]] * len(sites)
    curves = place_streamlines(vectors, sample_points=sites, separation=2., step=.25, integrator="euler")
    assert curves
    for curve in curves:
        assert ((curve >= [0, 0]) & (curve <= [12, 10])).all()
        np.testing.assert_allclose(curve[:, 1], curve[0, 1], atol=1e-12)
    with pytest.raises(RuntimeError, match="trial budget"):
        place_streamlines(vectors, sample_points=sites, separation=2., step=.25, max_trials=1)


def test_layout_zero_field_and_invalid_scale():
    grid = np.zeros((4, 5, 2))
    assert place_streamlines(grid, separation=.5) == []
    # 中心的反向量恰好抵消：不调用任何第三方 UI，也不在空候选队列取元素。
    x = np.linspace(-1., 1., 5)
    cancelling = np.stack([np.broadcast_to(x, (4, 5)), np.zeros((4, 5))], axis=-1)
    output = place_streamlines(cancelling, separation=.5)
    assert all(len(line) >= 2 and np.isfinite(line).all() for line in output)
    for params in [
        {"separation": 0}, {"separation": 1.e-12}, {"separation": .5, "saturation_ratio": .9},
        {"separation": .5, "step": 1.e-20}, {"separation": .5, "integrator": "rk4"},
        {"separation": .5, "max_trials": 1_000_001},
    ]:
        with pytest.raises(ValueError):
            place_streamlines(grid, **params)
