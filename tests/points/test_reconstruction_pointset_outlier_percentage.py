import numpy as np
import pytest

from sindre_cgal.reconstruction import pointset_outlier_removal


@pytest.fixture
def six_points():
    # Independent CGAL 6.2.1 oracle: k=2, average spacing=2.4055555555555554.
    x = [0.0, 0.1, 0.2, 0.4, 3.0, 20.0]
    return np.column_stack((x, np.zeros((6, 2))))


@pytest.mark.parametrize(
    ("percent", "radius", "keep"),
    [(100.0, 0.0, 0), (0.0, 0.0, 6), (100.0, 0.5, 4),
     (20.0, 0.5, 4), (10.0, 0.5, 5), (25.0, 100.0, 6), (10.0, 0.0, 5)],
)
def test_outlier_percentage_matches_pinned_cgal_oracle(six_points, percent, radius, keep):
    original = six_points.copy()
    result = pointset_outlier_removal(six_points, 2, radius, max_remove_percent=percent)
    assert result.shape == (keep, 3)
    assert result.dtype == np.float64
    np.testing.assert_array_equal(result[np.argsort(result[:, 0])], original[:keep])
    np.testing.assert_array_equal(six_points, original)


@pytest.mark.parametrize("radius", [0.0, 0.5, 1.0, 100.0])
def test_explicit_100_percent_matches_default(six_points, radius):
    np.testing.assert_array_equal(
        pointset_outlier_removal(six_points, 2, radius, max_remove_percent=100.0),
        pointset_outlier_removal(six_points, 2, radius),
    )


@pytest.mark.parametrize("percent", [-1.0, 100.01, np.nan, np.inf, -np.inf])
def test_invalid_outlier_percentage_is_rejected(six_points, percent):
    with pytest.raises(ValueError, match="max_remove_percent"):
        pointset_outlier_removal(six_points, 2, 0.5, max_remove_percent=percent)


def test_outlier_percentage_is_keyword_only(six_points):
    with pytest.raises(TypeError):
        pointset_outlier_removal(six_points, 2, 0.5, 10.0)
