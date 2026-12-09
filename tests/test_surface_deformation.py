import numpy as np
import pytest

from compas_cgal.deformation import deform_mesh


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
