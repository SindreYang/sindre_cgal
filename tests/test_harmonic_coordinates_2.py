"""原生有限元调和坐标的域、边界插值和节点读取。"""
import numpy as np
import pytest

from sindre_cgal.interpolation import HarmonicCoordinates2


def test_harmonic_domain_and_native_vertex_coordinate_modes():
    polygon = np.array([[0., 0], [3, 0], [3, 1], [1, 1], [1, 3], [0, 3]])
    h = HarmonicCoordinates2(polygon, max_edge_length=0.4)
    v, f, on_boundary = h.get_delaunay_domain()
    assert f.shape[1] == 3 and f.max() < len(v)
    assert on_boundary.any() and (~on_boundary).any()
    all_rows = h.get_all_node_weights()
    np.testing.assert_allclose(all_rows.sum(axis=1), 1)
    np.testing.assert_allclose(all_rows @ polygon, v, atol=1e-7)
    np.testing.assert_allclose(h.get_node_weights([0, 3, 0]), all_rows[[0, 3, 0]])
    q = np.array([[0., 0], [.5, .5], [3., .5], [2., 2.]])
    ans = h.get_weights(q)
    np.testing.assert_allclose(ans[:3] @ polygon, q[:3], atol=1e-8)
    np.testing.assert_allclose(ans[0], [1, 0, 0, 0, 0, 0])
    assert np.isnan(ans[-1]).all()
    with pytest.raises(ValueError, match="range"):
        h.get_node_weights([len(v)])


@pytest.mark.parametrize("step", [0., -0.5, float("nan"), 1e-6])
def test_harmonic_rejects_degenerate_resolution(step):
    with pytest.raises(ValueError):
        HarmonicCoordinates2([[0, 0], [3, 0], [0, 3]], max_edge_length=step)
