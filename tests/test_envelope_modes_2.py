"""包络保持圆弧、空胞、无界获胜片段和输入源。"""
import numpy as np
import pytest

from sindre_cgal.envelope_2 import get_curved_envelope, get_linear_envelope


def test_monotone_circular_arcs_support_exact_branch_selection_and_ties():
    up = [[-1, 0], [0, 1], [1, 0]]
    down = [[-1, 0], [0, -1], [1, 0]]
    bottom = get_curved_envelope(arcs=[up, down, down], side="lower", x_monotone=True)
    top = get_curved_envelope(arcs=[up, down], side="upper", x_monotone=True)
    np.testing.assert_array_equal(bottom.bounds, [[-np.inf, -1], [-1, 1], [1, np.inf]])
    assert bottom.kinds.tolist() == [0, 2, 0]
    assert top.kinds.tolist() == [0, 3, 0]
    assert bottom.interval_sources.tolist() == [1, 2]
    np.testing.assert_allclose(top.supports[1, :3], [0, 0, 1])


def test_general_arcs_use_the_upstream_decomposition():
    major = [[-1, 0], [0, -1], [0, 1]]
    for side in ("lower", "upper"):
        diagram = get_curved_envelope(arcs=[major], side=side)
        assert np.count_nonzero(diagram.kinds) >= 1
        assert diagram.interval_sources.tolist() == [0] * np.count_nonzero(diagram.kinds)
        assert diagram.events[:, 0].min() == -1
        assert diagram.events[:, 0].max() == 1
    with pytest.raises(ValueError, match="not x-monotone"):
        get_curved_envelope(arcs=[major], x_monotone=True)


def test_linear_envelope_keeps_empty_intervals_and_true_unbounded_winners():
    bounded = get_linear_envelope([[0, 0, 0, 1, 0], [0, 3, 1, 4, 1]])
    assert bounded.kinds.tolist() == [0, 1, 0, 1, 0]
    np.testing.assert_array_equal(bounded.bounds[2], [1, 3])
    empty = get_linear_envelope()
    np.testing.assert_array_equal(empty.bounds, [[-np.inf, np.inf]])
    assert empty.kinds.tolist() == [0]
    lower = get_linear_envelope([[2, 0, 0, 1, 1], [1, 0, 0, 1, 0]])
    np.testing.assert_array_equal(lower.bounds, [[-np.inf, 0], [0, np.inf]])
    assert lower.kinds.tolist() == [1, 1]
    assert lower.interval_sources.tolist() == [0, 1]
    with pytest.raises(ValueError, match="must not be vertical"):
        get_linear_envelope([[2, 0, 0, 0, 1]])
