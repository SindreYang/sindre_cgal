"""几何包围体的补充原生入口。参数和结果使用世界坐标单位。"""
import operator

import numpy as np


def _rows(points, dimension=None):
    x = np.asarray(points, dtype=np.float64, order="C")
    if x.ndim != 2 or (dimension is not None and x.shape[1] != dimension):
        raise ValueError("Expected a point array of the required dimension")
    return x


def get_minimum_enclosing_ellipse(points):
    """二维最小包围椭圆，返回 (center, quadratic)，满足 (x-c)Q(x-c)^T <= 1。"""
    from sindre_cgal import _bounding_planar_modes as native
    return native.ellipse(_rows(points, 2))


def get_minimum_enclosing_parallelogram(points):
    """返回原生最小面积平行四边形的四个有序世界坐标角点。"""
    from sindre_cgal import _bounding_planar_modes as native
    return native.parallelogram(_rows(points, 2))


def get_minimum_enclosing_strip(points):
    """二维最窄条带，返回两行单位法线直线 (a,b,c) 以及世界单位宽度。"""
    from sindre_cgal import _bounding_planar_modes as native
    return native.strip(_rows(points, 2))


def get_rectangular_p_centers(points, p):
    """平面 2/3/4 中心 L∞ 覆盖，返回 (centers, radius)，半径是边长的一半。"""
    if isinstance(p, (bool, np.bool_)):
        raise ValueError("p must be an integer in 2, 3 or 4")
    from sindre_cgal import _bounding_planar_modes as native
    return native.centers(_rows(points, 2), operator.index(p))


def get_approximate_nd_ellipsoid(points, *, epsilon=0.05):
    """任意 2–16 维原生近似最小包围椭球，返回 (center, quadratic, achieved_epsilon)。"""
    from sindre_cgal import _bounding_nd_modes as native
    return native.approximate_ellipsoid(_rows(points), float(epsilon))


def get_exact_nd_enclosing_sphere(points):
    """1–32 维原生精确最小包围球；返回 float64 中心、半径和原支撑点行号。"""
    from sindre_cgal import _bounding_nd_modes as native
    return native.sphere(_rows(points))


def get_exact_nd_enclosing_annulus(points):
    """1–20 维精确最小环带，返回 (center, inner_radius, outer_radius)。

    CGAL 优化平方半径之差。输出为 float64，内外半径按输出中心复核。
    """
    from sindre_cgal import _bounding_nd_modes as native
    return native.annulus(_rows(points))


def get_minimum_enclosing_ball_of_balls(centers, radii, *, exact=False):
    """三维球列最小包围球：可选精确根式内部求解，输出仍为 float64。

    返回 (center, radius, support_ids)，support_ids 指向原始球行号。
    """
    from sindre_cgal import _bounding_ball_collection as native
    sizes = np.asarray(radii, dtype=np.float64, order="C")
    if sizes.ndim != 1:
        raise ValueError("Expected one radius per ball")
    return (native.exact_balls if exact else native.float_balls)(_rows(centers, 3), sizes)


def get_minimum_enclosing_ball_with_support(points):
    """二维/三维最小包围球及原生支撑点行号；同坐标重复点返回首个行号。"""
    x = _rows(points)
    if x.shape[1] == 2:
        from sindre_cgal import _bounding_planar_modes as native
        return native.circle_support(x)
    if x.shape[1] == 3:
        from sindre_cgal import _bounding_ball_collection as native
        return native.points_3(x)
    raise ValueError("Expected two- or three-dimensional points")
