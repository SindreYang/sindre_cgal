"""平面圆、直线与圆弧的 CGAL 精确交集。"""
import numpy as np


def _array(value, shape):
    """转换坐标并检查几何对象的数组形状。"""
    arr = np.asarray(value, dtype=np.float64, order="C")
    if arr.shape != shape:
        raise ValueError(f"Expected coordinates with shape {shape}")
    return arr


def intersect_circles(first, second):
    """返回 (points, multiplicities, coincident)，圆为 (cx, cy, radius)。

    半径须严格为正。返回字典序 (N,2) 交点及 CGAL 代数重数；
    相切时重数为 2，无交点或重合时数组为空，用布尔值区分。
    对输入浮点数按精确有理数分类，交点坐标转换回 float64。
    """
    from compas_cgal import _circular_intersections

    return _circular_intersections.circles(_array(first, (3,)), _array(second, (3,)))


def intersect_line_circle(line, circle):
    """返回 (points, multiplicities)；两点 (2,2) 定义无限直线，不裁到线段。"""
    from compas_cgal import _circular_intersections

    return _circular_intersections.line_circle(_array(line, (2, 2)), _array(circle, (3,)))


def intersect_circular_arcs(first, second):
    """返回 (points, multiplicities, overlapping_arcs)。

    每条输入圆弧为 (3,2)，依次为起点、弧上一点、终点；不接受共线或重合三点。
    重叠圆弧数组 (K,7) 每行为 cx,cy,r,sx,sy,tx,ty，从 s 到 t 逆时针。
    孤立端点单独返回，重叠弧端点不在 points 中重复；交点重数沿用 CGAL。
    """
    from compas_cgal import _circular_intersections

    return _circular_intersections.arcs(_array(first, (3, 2)), _array(second, (3, 2)))
