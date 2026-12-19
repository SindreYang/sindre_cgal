import numpy as np
import pytest

from sindre_cgal.deformation import deform_mesh


V = np.array([[0., 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2]])
F = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]


@pytest.mark.parametrize("method", ["arap", "spokes_and_rims", "sre_arap"])
def test_deformation_reaches_control_and_preserves_outside_roi(method):
    original = V.copy()
    target = [[0., 0, 2.2]]
    result = deform_mesh((V, F), [2, 3], [3], target, method=method)
    np.testing.assert_allclose(result[3], target[0])
    np.testing.assert_array_equal(result[:2], original[:2])
    np.testing.assert_array_equal(V, original)


def test_deformation_rejects_controls_outside_roi():
    with pytest.raises(ValueError, match="ROI"):
        deform_mesh((V, F), [1, 2], [3], [[0, 0, 2.2]])


@pytest.mark.parametrize("indices", [[0, 2**32], [0, -1], [0., 1.]])
def test_deformation_does_not_coerce_invalid_roi_indices(indices):
    with pytest.raises(ValueError):
        deform_mesh((V, F), indices, [0], [[0, 0, .1]])


def test_sre_arap_alpha_preserves_default_and_changes_only_free_vertices():
    """原生默认结果不变，改变旋转权重时保持控制点和 ROI 边界。"""
    target = [[0.3, 0.2, 2.2]]
    args = ((V, F), [2, 3], [3], target)
    default = deform_mesh(*args, method="sre_arap")
    explicit = deform_mesh(*args, method="sre_arap", sre_arap_alpha=0.02)
    np.testing.assert_allclose(default, explicit, rtol=0, atol=1e-12)
    unregularized = deform_mesh(*args, method="sre_arap", sre_arap_alpha=0)
    regularized = deform_mesh(*args, method="sre_arap", sre_arap_alpha=1)
    for result in (unregularized, regularized):
        np.testing.assert_array_equal(result[:2], V[:2])
        np.testing.assert_allclose(result[3], target[0])
    assert not np.allclose(unregularized[2], regularized[2], rtol=0, atol=1e-8)


@pytest.mark.parametrize("alpha", [-1, np.inf, np.nan])
def test_sre_arap_alpha_rejects_out_of_range_values(alpha):
    with pytest.raises(ValueError, match="sre_arap_alpha"):
        deform_mesh((V, F), [2, 3], [3], [[0, 0, 2.2]], method="sre_arap", sre_arap_alpha=alpha)


@pytest.mark.parametrize("method", ["arap", "spokes_and_rims"])
def test_sre_arap_alpha_rejects_other_methods(method):
    with pytest.raises(ValueError, match="only available"):
        deform_mesh((V, F), [2, 3], [3], [[0, 0, 2.2]], method=method, sre_arap_alpha=0.02)
