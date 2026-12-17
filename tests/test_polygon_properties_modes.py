"""原生 Polygon_2 极点、循环等价和投影 traits 的单独验收用例。"""

import numpy as np
import pytest

from sindre_cgal.polygon_properties import (
    are_polygon_rings_cyclically_equal,
    classify_points_in_projected_polygon,
    get_polygon_extreme_indices,
    get_projected_polygon_properties,
)


def test_extrema_tie_and_original_row_after_duplicate_cleanup():
    ring = np.array([[3, 2], [3, 2], [0, 2], [0, 0], [3, 0], [3, 2]])
    output = get_polygon_extreme_indices(ring)
    np.testing.assert_array_equal(output, [3, 0, 0, 3])
    assert output.dtype == np.int64
    np.testing.assert_array_equal(get_polygon_extreme_indices([[8, 2]]), [0] * 4)
    with pytest.raises(ValueError):
        get_polygon_extreme_indices(np.empty((0, 2)))


def test_cyclic_and_unequal_region_representation():
    ring = np.array([[0, 0], [3, 0], [3, 2], [0, 2]])
    assert are_polygon_rings_cyclically_equal(ring, np.roll(ring, 2, axis=0))
    assert are_polygon_rings_cyclically_equal(ring, np.vstack([ring, ring[0]]))
    assert not are_polygon_rings_cyclically_equal(ring, ring[::-1])
    assert not are_polygon_rings_cyclically_equal(ring, np.insert(ring, 1, [1, 0], axis=0))
    assert are_polygon_rings_cyclically_equal(np.empty((0, 2)), np.empty((0, 2)))
    with pytest.raises(ValueError, match="nonconsecutive"):
        are_polygon_rings_cyclically_equal(np.insert(ring, 2, ring[0], axis=0), ring)


@pytest.mark.parametrize("plane,axes", [("xy", (0, 1)), ("xz", (0, 2)), ("yz", (1, 2))])
def test_native_projected_properties_classification_extrema_and_cyclic_equality(plane, axes):
    ring = np.zeros((4, 3))
    ring[:, axes] = [[0, 0], [3, 0], [3, 2], [0, 2]]
    ignored = ({0, 1, 2} - set(axes)).pop()
    ring[:, ignored] = [14, 23, -6, 220]
    result = get_projected_polygon_properties(ring, projection=plane)
    assert result == (True, True, 6., 1)
    assert get_projected_polygon_properties(ring[::-1], projection=plane) == (True, True, -6., -1)

    queries = np.full((4, 3), 999.)
    queries[:, axes] = [[1, 1], [0, 0], [3, 1], [3.01, 0]]
    np.testing.assert_array_equal(
        classify_points_in_projected_polygon(ring, queries, projection=plane), [1, 0, 0, -1],
    )
    np.testing.assert_array_equal(
        classify_points_in_projected_polygon(ring[::-1], queries, projection=plane, classification="oriented"),
        [-1, 0, 0, 1],
    )
    np.testing.assert_array_equal(get_polygon_extreme_indices(ring, projection=plane), [0, 2, 2, 0])
    flat = np.roll(ring, 2, axis=0)
    flat[:, ignored] = 0.
    assert are_polygon_rings_cyclically_equal(ring, flat, projection=plane)


def test_projection_that_crosses_or_collapses_is_not_repaired():
    ring = [[0, 0, 0], [2, 2, 1], [0, 2, 2], [2, 0, 3]]
    result = get_projected_polygon_properties(ring, projection="xy")
    assert result == (False, False, None, None)
    with pytest.raises(ValueError, match="simple"):
        classify_points_in_projected_polygon(ring, [[1, 1, 9]], projection="xy")
    with pytest.raises(ValueError, match="too few"):
        get_projected_polygon_properties([[0, 0, 0], [0, 0, 1], [2, 0, 2]], projection="xy")
    with pytest.raises(ValueError, match="projection"):
        get_polygon_extreme_indices(ring, projection="oblique")
    with pytest.raises(ValueError, match="finite"):
        get_polygon_extreme_indices([[0, 0], [np.nan, 1]])
