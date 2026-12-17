"""独立 CORE 扩展的解析折面、源顺序与原生尺寸守卫。"""
import numpy as np
import pytest

from sindre_cgal.geodesics_exact_sqrt import get_exact_sqrt_geodesic_distances


def hinge():
    # 两个三角形沿 x 轴折成直角。在 2D 展开后，两个非共边端点
    # 相差 .3、1.9，直线穿过公共边内部。
    vertices = np.array([[0.,0.,0.],[2.,0.,0.],[.3,.8,0.],[.6,0.,1.1]])
    faces = np.array([[0,1,2],[1,0,3]],dtype=np.int32)
    return vertices,faces


def test_core_sqrt_analytic_hinge_distance_and_repeat_target():
    v,f = hinge()
    d,source = get_exact_sqrt_geodesic_distances((v,f),[2,2],[3,2,3],return_sources=True)
    expected = np.sqrt(.3**2+1.9**2)
    np.testing.assert_allclose(d,[expected,0.,expected],rtol=3e-14,atol=1e-14)
    np.testing.assert_array_equal(source,[0,0,0])

    # 等距变换下恢复世界尺度，不商掉用户输入单位。
    moved = v*8+[256.,-128.,64.]
    d = get_exact_sqrt_geodesic_distances((moved,f),[2],[3])
    np.testing.assert_allclose(d,[expected*8],rtol=3e-14)


def test_core_source_ordinals_for_disconnected_queries():
    v,f = hinge()
    v2 = np.vstack((v,v+[8,0,0]))
    f2 = np.vstack((f,f+4))
    d,ids = get_exact_sqrt_geodesic_distances((v2,f2),[2],[3,7],return_sources=True)
    assert d[0]>0 and np.isposinf(d[1])
    np.testing.assert_array_equal(ids,[0,-1])
    d,ids = get_exact_sqrt_geodesic_distances((v2,f2),[6,2],[3,7],return_sources=True)
    np.testing.assert_allclose(d,[np.hypot(.3,1.9)]*2,rtol=3e-14)
    np.testing.assert_array_equal(ids,[1,0])


@pytest.mark.parametrize("sources", [[],[True],[2.0],[2**63],[2]*65])
def test_core_source_guard(sources):
    with pytest.raises(ValueError,match="[Ss]ource"):
        get_exact_sqrt_geodesic_distances(hinge(),sources)


def test_core_size_and_geometry_guards():
    with pytest.raises(ValueError,match="4096"):
        get_exact_sqrt_geodesic_distances((np.zeros((4097,3)), [[0,1,2]]),[0])
    v,f = hinge()
    v[2] = [1.,0.,0.]
    with pytest.raises(ValueError,match="degenerate"):
        get_exact_sqrt_geodesic_distances((v,f),[2])
