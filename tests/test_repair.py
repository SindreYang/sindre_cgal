"""CGAL 原生自相交检测和精确切分回归。"""
import numpy as np
import pytest

from compas_cgal.repair import autorefine, get_self_intersections, has_self_intersections


def test_crossing_triangles():
    v = np.array([[0, 0, 0], [2, 0, 0], [0, 2, 0],
                  [0.5, 0.5, -1], [0.5, 0.5, 1], [1, 0.5, 0]])
    f = np.array([[0, 1, 2], [3, 4, 5]])
    assert has_self_intersections(v, f)
    np.testing.assert_array_equal(get_self_intersections(v, f), [[0, 1]])
    out_v, out_f = autorefine(v, f)
    assert len(out_f) >= len(f)
    assert np.isfinite(out_v).all()
    assert not has_self_intersections(out_v, out_f)
    assert get_self_intersections(out_v, out_f).shape == (0, 2)


def test_shared_edge_not_intersection():
    v = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]])
    f = np.array([[0, 1, 2], [1, 3, 2]])
    assert not has_self_intersections(v, f)
    assert get_self_intersections(v, f).shape == (0, 2)


def test_degenerate_face():
    v = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0]])
    f = np.array([[0, 1, 2]])
    np.testing.assert_array_equal(get_self_intersections(v, f), [[0, 0]])
    assert has_self_intersections(v, f)


def test_empty_faces():
    v = np.empty((0, 3))
    f = np.empty((0, 3), dtype=np.int32)
    assert not has_self_intersections(v, f)
    assert get_self_intersections(v, f).shape == (0, 2)


@pytest.mark.parametrize("f", [[[0, 1, -1]], [[0, 1, 9]], [[0.0, 1.0, 2.0]]])
def test_bad_indices(f):
    with pytest.raises(ValueError):
        get_self_intersections(np.eye(3), f)


def test_nonfinite_coordinates():
    v = np.eye(3)
    v[0, 0] = np.nan
    with pytest.raises(ValueError):
        has_self_intersections(v, [[0, 1, 2]])
