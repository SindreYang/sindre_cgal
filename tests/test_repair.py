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


def test_alpha_wrap_open_mesh():
    from compas_cgal.repair import alpha_wrap

    v = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    f = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2]])
    out_v, out_f = alpha_wrap(v, f, alpha=0.25, offset=0.025)
    assert len(out_f) > 0
    assert np.isfinite(out_v).all()
    assert not has_self_intersections(out_v, out_f)
    edges = np.sort(np.concatenate([out_f[:, [0, 1]], out_f[:, [1, 2]], out_f[:, [2, 0]]]), axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    assert np.all(counts == 2)


@pytest.mark.parametrize("alpha,offset", [(0, 0.1), (0.1, -1), (np.inf, 0.1), (0.1, np.nan)])
def test_alpha_wrap_bad_parameters(alpha, offset):
    from compas_cgal.repair import alpha_wrap

    with pytest.raises(ValueError):
        alpha_wrap(np.eye(3), [[0, 1, 2]], alpha=alpha, offset=offset)


def test_alpha_wrap_degenerate():
    from compas_cgal.repair import alpha_wrap

    with pytest.raises(ValueError):
        alpha_wrap([[0, 0, 0], [1, 0, 0], [2, 0, 0]], [[0, 1, 2]], alpha=0.1, offset=0.01)


@pytest.mark.parametrize("iterations,grid_size", [(0, 23), (5, 0), (5, 52)])
def test_autorefine_invalid_parameters(iterations, grid_size):
    with pytest.raises(ValueError):
        autorefine(np.eye(3), [[0, 1, 2]], iterations=iterations, grid_size=grid_size)


def test_nonmanifold_soup_retains_original_face_ids():
    # 三个面共享同一条边；第四个面穿过第一个面。
    v = np.array([[0, 0, 0], [2, 0, 0], [0, 2, 0], [0, -2, 0],
                  [0, 0, 2], [0.5, 0.5, -1], [0.5, 0.5, 1], [1, 0.5, 0]])
    f = np.array([[0, 1, 2], [1, 0, 3], [0, 1, 4], [5, 6, 7]])
    pairs = get_self_intersections(v, f)
    assert (0, 3) in {tuple(p) for p in pairs}
    assert has_self_intersections(v, f)


def test_empty_autorefine():
    v = np.empty((0, 3))
    f = np.empty((0, 3), dtype=np.int32)
    out_v, out_f = autorefine(v, f)
    assert out_v.shape == (0, 3)
    assert out_f.shape == (0, 3)
