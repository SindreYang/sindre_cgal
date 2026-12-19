"""检查连续路径、绕序、退化输入和阈值边界。"""
import numpy as np
import pytest

from sindre_cgal.polylines import get_frechet_distance_interval, is_frechet_distance_larger


def test_same_curve_different_subdivision_and_pauses():
    a = [[0, 0], [10, 0]]
    b = [[0, 0], [0, 0], [2, 0], [3, 0], [10, 0]]
    assert not is_frechet_distance_larger(a, b, 0)
    lo, hi = get_frechet_distance_interval(a, b, error=1e-5)
    assert lo == 0 and hi <= 1e-5


@pytest.mark.parametrize("dimension, offset, exact", [(2, [0, 2], 2), (3, [0, 3, 4], 5)])
def test_parallel_translation(dimension, offset, exact):
    a = np.zeros((2, dimension))
    a[1, 0] = 10
    b = a + offset
    assert is_frechet_distance_larger(a, b, exact - 0.01)
    assert not is_frechet_distance_larger(a, b, exact)
    lo, hi = get_frechet_distance_interval(a, b, error=1e-5)
    assert lo <= exact <= hi and hi - lo <= 1e-5


def test_reverse_same_point_set_is_not_zero():
    a = [[0, 0], [7, 0], [10, 0]]
    assert is_frechet_distance_larger(a, a[::-1], 9.999)
    assert not is_frechet_distance_larger(a, a[::-1], 10)


def test_single_points_and_loops():
    assert is_frechet_distance_larger([[0,0]], [[0,0], [0,3], [0,0]], 2.9)
    assert not is_frechet_distance_larger([[0,0]], [[0,0], [0,3], [0,0]], 3)
    assert get_frechet_distance_interval([[0,0]], [[0,0]], error=1e-5) == (0, 0)
    assert is_frechet_distance_larger([[0,0]], [[0,3]], 2.9)
    assert not is_frechet_distance_larger([[0,0]], [[0,3]], 3)


def test_internal_order_barrier():
    a = [[0, 0], [4, 0], [0, 0], [10, 0]]
    b = [[0, 0], [10, 0]]
    assert is_frechet_distance_larger(a, b, 1.99)
    assert not is_frechet_distance_larger(a, b, 2)
    lo, hi = get_frechet_distance_interval(a, b, error=1e-6)
    assert lo <= 2 <= hi and hi - lo <= 1e-6


@pytest.mark.parametrize("a,b,threshold", [
    (np.empty((0,2)), [[0,0]], 2),
    ([[0,0,1]], [[0,0]], 2),
    ([[0,np.inf]], [[0,0]], 2),
    ([[0,0]], [[0,0]], -2),
    ([[0,0]], [[0,0]], np.nan),
])
def test_invalid(a,b,threshold):
    with pytest.raises(ValueError):
        is_frechet_distance_larger(a, b, threshold)


@pytest.mark.parametrize("error", [0, 1e-30])
def test_precision_limit(error):
    with pytest.raises(ValueError):
        get_frechet_distance_interval([[0, 0]], [[0, 3]], error=error)


def test_threshold_not_skipped_by_rounding_in_bounding_box():
    assert is_frechet_distance_larger([[-1e-17, 0]], [[1, 0]], 1)
    lo, hi = get_frechet_distance_interval([[-1e-17, 0]], [[1, 0]], error=1e-12)
    assert lo < 1 < hi and hi - lo <= 1e-12
