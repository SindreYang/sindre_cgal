import numpy as np
import pytest

from sindre_cgal.interpolation import get_surface_neighbor_coordinates
from sindre_cgal.interpolation import get_surface_neighbor_indices


_AXIAL = np.array([[-6., 0., 0.], [6., 0., 0.], [0., -8., 0.], [0., 8., 0.]])
_NORMAL = [[0., 0., 1.]]
_CENTER = [[0., 0., 0.]]
_QUERIES = (get_surface_neighbor_coordinates, get_surface_neighbor_indices)


@pytest.mark.parametrize("get", _QUERIES)
def test_surface_certificate_uses_farthest_vertex_and_strict_squared_bound(get):
    # Voronoi 截面是 [-3,3] × [-4,4]。最远顶点距离恰为 5。
    limit = np.nextafter(10., np.inf)
    queries = _CENTER * 3
    results = get(_AXIAL, queries, _NORMAL * 3, return_certificate=True, radius=[8., 10., limit])
    np.testing.assert_array_equal(results[-1], [False, False, True])
    np.testing.assert_array_equal(results[0], [0, 4, 8, 12])
    np.testing.assert_array_equal(results[1], np.tile(np.arange(4), 3))
    default = get(_AXIAL, queries, _NORMAL * 3)
    for before, after in zip(default, results[:-1]):
        np.testing.assert_array_equal(before, after)
    assert not get(_AXIAL, _CENTER, _NORMAL, return_certificate=True)[-1][0]


@pytest.mark.parametrize("get", _QUERIES)
def test_surface_certificate_outside_ball_invariance_and_negative_counterexample(get):
    # 未见站点 (5,7,0) 超过旧样本的 8，却更靠近边界角 (3,4,0)，故能切掉一角。
    original = get(_AXIAL, _CENTER, _NORMAL, return_certificate=True)
    assert not original[-1][0]
    close = get(np.vstack((_AXIAL, [5., 7., 0.])), _CENTER, _NORMAL, return_certificate=True)
    assert 4 in close[1]

    # 距离 >10 的新站点不改变邻居或已归一化的面积坐标，哪怕不在切平面上。
    stable = get(_AXIAL, _CENTER, _NORMAL, return_certificate=True, radius=10.01)
    enlarged = get(np.vstack((_AXIAL, [6., 8., 3.], [-30., 10., -2.])), _CENTER, _NORMAL,
                   return_certificate=True)
    assert stable[-1][0] and enlarged[-1][0]
    for before, after in zip(stable[:-1], enlarged[:-1]):
        np.testing.assert_array_equal(before, after)


@pytest.mark.parametrize("get", _QUERIES)
def test_surface_certificate_unbounded_extent_and_existing_sites(get):
    # 恰好查询凸包边上的已知点，普通结果仍返回该点，但其 cell 无界，不能认证。
    hull_site = get(_AXIAL, [[6., 0., 0.], [7., 0., 0.]], _NORMAL * 2,
                   return_certificate=True, radius=100.)
    np.testing.assert_array_equal(hull_site[0], [0, 1, 1])
    np.testing.assert_array_equal(hull_site[1], [1])
    np.testing.assert_array_equal(hull_site[-1], [False, False])

    # 内部已知点并不必须拒绝；使用其原生剖分的完整有限一环。
    same = get(np.vstack((_AXIAL, [0., 0., 0.])), _CENTER * 2, _NORMAL * 2,
               return_certificate=True, radius=[10., 11.])
    np.testing.assert_array_equal(same[0], [0, 1, 2])
    np.testing.assert_array_equal(same[1], [4, 4])
    np.testing.assert_array_equal(same[-1], [False, True])

    line = get([[-2., 0., 0.], [-1., 0., 0.], [1., 0., 0.]], _CENTER, _NORMAL,
               return_certificate=True, radius=100.)
    np.testing.assert_array_equal(line[0], [0, 0])
    np.testing.assert_array_equal(line[-1], [False])


@pytest.mark.parametrize("get", _QUERIES)
def test_surface_certificate_radius_input_contract(get):
    with pytest.raises(ValueError, match="return_certificate"):
        get(_AXIAL, _CENTER, _NORMAL, radius=11.)
    with pytest.raises(ValueError, match="does not contain"):
        get(_AXIAL, _CENTER, _NORMAL, return_certificate=True, radius=7.9)
    with pytest.raises(ValueError, match="one search radius"):
        get(_AXIAL, _CENTER, _NORMAL, return_certificate=True, radius=[10., 11.])
    for radius in (-1., np.inf, np.nan, True):
        with pytest.raises(ValueError, match="finite non-negative"):
            get(_AXIAL, _CENTER, _NORMAL, return_certificate=True, radius=radius)
    no_queries = get(_AXIAL, np.empty((0, 3)), np.empty((0, 3)), return_certificate=True)
    assert no_queries[-1].dtype == np.bool_ and no_queries[-1].size == 0
    np.testing.assert_array_equal(no_queries[0], [0])
