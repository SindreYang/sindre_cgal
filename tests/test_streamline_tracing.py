import numpy as np
import pytest

from compas_cgal.streamlines import StreamlineStop as Stop
from compas_cgal.streamlines import trace_streamlines


def test_horizontal_uniform_field_in_world_coordinates():
    field = np.tile([7.0, 0], (4, 5, 1))
    curves, stopped = trace_streamlines(field, [[12, -3.5]], origin=(10, -5), spacing=(2, 1), step=0.7)
    p = curves[0]
    np.testing.assert_allclose(p[[0, -1]], [[10, -3.5], [18, -3.5]])
    np.testing.assert_allclose(p[:, 1], -3.5)
    np.testing.assert_allclose(np.unique(np.diff(p[:, 0])[1:-1].round(10)), [0.7])
    assert np.sum(np.all(p == [12, -3.5], axis=1)) == 1
    np.testing.assert_array_equal(stopped, [[Stop.BOUNDARY, Stop.BOUNDARY]])


def test_direction_and_budget_for_regular_grid():
    field = np.tile([1.0, 0], (9, 9, 1))
    curves, reasons = trace_streamlines(field, [[4, 4], [6, 6]], direction="backward", max_steps=2, step=0.5)
    np.testing.assert_allclose(curves, [[[3, 4], [3.5, 4], [4, 4]], [[5, 6], [5.5, 6], [6, 6]]])
    np.testing.assert_array_equal(reasons, [[Stop.STEP_LIMIT, Stop.NOT_REQUESTED]] * 2)


def test_boundary_seed_points_outward_clip_without_duplicate():
    field = np.tile([4.0, 3], (5, 5, 1))
    curves, reasons = trace_streamlines(field, [[4, 2], [2, 4]], direction="forward", step=0.5)
    np.testing.assert_allclose(curves, [[[4, 2]], [[2, 4]]])
    np.testing.assert_array_equal(reasons, [[Stop.NOT_REQUESTED, Stop.BOUNDARY]] * 2)


def test_zero_field_and_exact_cancellation_stagnate_without_nan():
    curves, reasons = trace_streamlines(np.zeros((3, 3, 2)), [[1, 1], [0, 0]])
    np.testing.assert_array_equal(curves, [[[1, 1]], [[0, 0]]])
    np.testing.assert_array_equal(reasons, [[Stop.STAGNANT, Stop.STAGNANT]] * 2)
    cancellation = np.array([[[1.0, 0], [-1.0, 0]], [[1.0, 0], [-1.0, 0]]])
    curves, reasons = trace_streamlines(cancellation, [[0.5, 0.5]])
    np.testing.assert_array_equal(curves[0], [[0.5, 0.5]])
    np.testing.assert_array_equal(reasons, [[Stop.STAGNANT, Stop.STAGNANT]])


def test_rotational_field_returns_one_numerical_loop():
    y, x = np.indices((17, 17))
    field = np.stack([-(y - 8), x - 8], axis=-1)
    curves, stopped = trace_streamlines(field, [[12, 8]], step=0.125, max_steps=500)
    p = curves[0]
    assert 190 < len(p) < 220
    assert np.linalg.norm(p[-1] - p[0]) <= 0.125 * 0.6
    assert np.linalg.norm(p[-1] - p[0]) > 0  # 不伪造闭合点
    np.testing.assert_allclose(np.linalg.norm(p - [8, 8], axis=1), 4, atol=0.001)
    np.testing.assert_array_equal(stopped, [[Stop.ALREADY_TRACED, Stop.NEAR_CLOSED]])


@pytest.mark.parametrize("strength", [1e-300, 1e300])
def test_unit_direction_not_speed_and_handles_extreme_components(strength):
    field = np.tile([strength, strength], (4, 4, 1))
    curves, reasons = trace_streamlines(field, [[1, 1]], step=0.5, direction="forward", max_steps=2)
    p = curves[0]
    np.testing.assert_allclose(np.linalg.norm(np.diff(p, axis=0), axis=1), 0.5)
    np.testing.assert_allclose(p[:, 0], p[:, 1])
    np.testing.assert_array_equal(reasons, [[Stop.NOT_REQUESTED, Stop.STEP_LIMIT]])


def test_nonuniform_grid_indexing_yx():
    y, x = np.indices((4, 8))
    field = np.stack([np.ones_like(x), 0.1 * x + 0.3 * y], axis=-1)
    seed = [3.0, 2.0]
    p, codes = trace_streamlines(field, [seed], direction="forward", max_steps=1, step=0.5)
    initial = np.array([1.0, 0.9])
    initial /= np.linalg.norm(initial)
    middle = seed + 0.25 * initial
    middle_v = np.array([1.0, 0.1 * middle[0] + 0.3 * middle[1]])
    middle_v /= np.linalg.norm(middle_v)
    np.testing.assert_allclose(p[0][-1], seed + 0.5 * middle_v)
    np.testing.assert_array_equal(codes, [[Stop.NOT_REQUESTED, Stop.STEP_LIMIT]])


def test_empty_and_strict_batch_constraints():
    field = np.zeros((2, 2, 2))
    curves, codes = trace_streamlines(field, np.empty((0, 2)))
    assert not curves and codes.shape == (0, 2)
    for parameters in [{"max_steps": 0}, {"max_steps": 5_000_001}, {"step": 0}, {"step": np.nan}, {"spacing": (1, 0)}, {"direction": "any"}, {"origin": (1e25, 0)}]:
        with pytest.raises(ValueError):
            trace_streamlines(field, [[0.5, 0.5]], **parameters)
    with pytest.raises(ValueError):
        trace_streamlines(np.full((2, 2, 2), np.nan), [[0.5, 0.5]])
    with pytest.raises(ValueError):
        trace_streamlines(field, [[2, 2]])
    with pytest.raises(ValueError):
        trace_streamlines(np.zeros((1, 2, 2)), [[0, 0]])
