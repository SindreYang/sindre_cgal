"""三维球面、平面、直线和圆的 CGAL 精确交集。"""
import numpy as np


def _array(value, shape):
    """转换浮点输入并严格验证数组形状。"""
    out = np.asarray(value, dtype=np.float64, order="C")
    if out.shape != shape:
        raise ValueError(f"Expected coordinates with shape {shape}")
    return out


def intersect_spheres(first, second):
    """返回 (points, circles, coincident)，球面为 (cx,cy,cz,r)，r>0。

    相切返回一个 (1,3) 点，相交成圆时返回一行
    (cx,cy,cz,r,nx,ny,nz)，法向为单位向量、最大绝对分量取正。
    不相交或完全重合时两数组为空，由 coincident 区分。
    用精确核分类，坐标转换为 float64。
    """
    from compas_cgal import _spherical_intersections

    return _spherical_intersections.spheres(_array(first, (4,)), _array(second, (4,)))


def intersect_plane_sphere(plane, sphere):
    """返回 (points, circles)，结果格式与两球面相同但没有重合状态。

    plane 为 a,b,c,d，平面方程是 ax+by+cz+d=0；法向不能为零。
    """
    from compas_cgal import _spherical_intersections

    return _spherical_intersections.plane_sphere(_array(plane, (4,)), _array(sphere, (4,)))


def intersect_line_sphere(line, sphere, *, segment=False):
    """返回 (points, multiplicities)，相切点重数为 2。

    line 为 (2,3) 的两个不同点。默认求无限直线；segment=True 求闭线段。
    """
    from compas_cgal import _spherical_intersections

    if not isinstance(segment, (bool, np.bool_)):
        raise TypeError("segment must be a boolean")
    return _spherical_intersections.line_sphere(_array(line, (2, 3)), _array(sphere, (4,)), bool(segment))


def intersect_circle_sphere(circle, sphere):
    """返回 (points, multiplicities, contained)，整圆在球面上时 contained=True。

    circle 为 (cx,cy,cz,r,nx,ny,nz)，法向无需单位长度；圆和球半径均须为正。
    交点按字典序输出，contained=True 或不相交时点和重数数组为空。
    """
    from compas_cgal import _spherical_intersections

    return _spherical_intersections.circle_sphere(_array(circle, (7,)), _array(sphere, (4,)))
