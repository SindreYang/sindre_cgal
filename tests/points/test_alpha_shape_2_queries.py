"""二维 Alpha 的原生分类、谱搜索、整体替换和实体分析回归。"""

import numpy as np
import pytest

from sindre_cgal.alpha_shape import AlphaClassification as C
from sindre_cgal.alpha_shape import AlphaShape2D

TRIANGLE = [[0, 0], [2, 0], [0, 2]]


def test_native_2d_classifies_query_point_and_selected_simplices():
    shape = AlphaShape2D(TRIANGLE)
    assert shape.classify_points([[0.2, 0.2], [10, 10]], 2).tolist() == [C.INTERIOR, C.EXTERIOR]
    assert shape.classify_simplices([[0], [1]], 0).tolist() == [C.SINGULAR, C.SINGULAR]
    assert shape.classify_simplices([[0, 1]], 1).tolist() == [C.SINGULAR]
    assert shape.classify_simplices([[0, 1]], 2).tolist() == [C.REGULAR]
    assert shape.classify_simplices([[0, 1, 2]], 1).tolist() == [C.EXTERIOR]
    assert shape.classify_simplices([[0, 1, 2]], 2).tolist() == [C.INTERIOR]
    with pytest.raises(ValueError, match="distinct"):
        shape.classify_simplices([[0, 0]], 2)
    with pytest.raises(ValueError, match="vertex ID"):
        shape.classify_simplices([[3]], 2)


def test_native_spectrum_exact_bounds_and_component_count():
    shape = AlphaShape2D(TRIANGLE)
    spectrum = shape.get_critical_alphas()
    first = shape.get_spectrum_entry(1, method="find")
    assert first is not None and first[1] == spectrum[first[0]] == 1
    assert shape.get_spectrum_entry(1, method="upper_bound")[1] == 2
    assert shape.get_spectrum_entry(np.nextafter(1.0, 0), method="lower_bound")[1] == 1
    assert shape.get_spectrum_entry(np.nextafter(1.0, 0), method="find") is None
    assert shape.get_spectrum_entry(100) is None
    assert shape.get_solid_component_count(0) == 0
    assert shape.get_solid_component_count(2) == 1
    assert shape.get_optimal_alpha(1) == pytest.approx(2)


def test_native_rebuild_preserves_previous_state_on_bad_input_and_keeps_mode():
    shape = AlphaShape2D(TRIANGLE)
    reference = shape.get_critical_alphas()
    with pytest.raises(ValueError, match="collinear"):
        shape.rebuild([[0, 0], [1, 0], [2, 0]])
    np.testing.assert_array_equal(shape.get_critical_alphas(), reference)
    shape.rebuild([[0, 0], [4, 0], [0, 4]])
    assert shape.get_solid_component_count(2) == 0
    assert shape.get_solid_component_count(8) == 1
    weighted = AlphaShape2D(TRIANGLE, weights=[0, 0, 0])
    weighted.rebuild(TRIANGLE, weights=[-3, -3, -3])
    assert weighted.get_solid_component_count(2) == 0
    assert weighted.get_solid_component_count(5) == 1
