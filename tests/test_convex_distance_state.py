from fractions import Fraction as F

import numpy as np
import pytest

from sindre_cgal.convex_distance import ConvexHullDistance, get_exact_convex_hull_distance
from sindre_cgal.geometry_primitives import get_convex_hull_distance


def _cartesian(h):
    return tuple(coord/h[-1] for coord in h[:-1])


def test_exact_distance_retains_non_dyadic_homogeneous_witness():
    # Nearest point to (1,0) on [0,0] -> [1,2] has barycentric t=1/5.
    left = [[1,0]]
    right = [[0,0],[1,2]]
    d = get_exact_convex_hull_distance(left,right)
    assert d["squared_distance"] == F(4,5)
    assert _cartesian(d["left_homogeneous"]) == (F(1),F(0))
    assert _cartesian(d["right_homogeneous"]) == (F(1,5),F(2,5))
    assert set(d["right_support_indices"]) == {0,1}
    assert get_convex_hull_distance(left,right)[0] == pytest.approx(float(F(4,5)))


def test_exact_distance_retains_subnormal_input_exponent():
    # The smallest binary64 point is valid; its squared distance is below
    # the smallest float64. Direct exact readback may not use to_double or ldexp.
    dyadic = np.nextafter(0,1)
    d = get_exact_convex_hull_distance([[0]],[[dyadic]])
    assert d["squared_distance"] == F(dyadic)**2
    assert _cartesian(d["right_homogeneous"]) == (F(dyadic),)
    with pytest.raises(OverflowError):
        get_convex_hull_distance([[0]],[[dyadic]])


def test_state_insert_reset_dimensions_degenerate_diagnostics():
    state = ConvexHullDistance()
    assert state.get_diagnostics() == {
        "ambient_dimension": -1,"left_count": 0,"right_count": 0,
        "left_support_count": 0,"right_support_count": 0,"degenerate": True,"valid": True,
    }
    assert state.get_exact_result() is None

    state.insert_right([4,0])
    assert state.get_diagnostics()["ambient_dimension"] == 2
    assert state.get_exact_result() is None
    state.insert_left([[0,0],[1,0]])
    assert state.get_diagnostics()["left_count"] == 2
    assert state.get_exact_result()["squared_distance"] == F(9)
    state.insert_right([[8,0],[2,0]])
    finite = state.get_exact_result()
    assert finite["squared_distance"] == F(1)
    assert finite["right_support_indices"] == (2,)

    with pytest.raises(ValueError,match="dimensions"):
        state.insert_left([1,2,3])
    assert state.get_exact_result() == finite
    state.set_left(None)
    assert state.get_exact_result() is None
    assert state.get_diagnostics()["right_support_count"] == 0
    state.set_left([[2,0]])
    assert state.get_exact_result()["squared_distance"] == F(0)

    state.set_points([],[])
    assert state.get_diagnostics()["ambient_dimension"] == -1
    state.set_points([[0,0,0]],[[2,0,0]])
    assert state.get_diagnostics()["ambient_dimension"] == 3
    assert state.get_exact_result()["squared_distance"] == 4
