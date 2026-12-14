"""二维轮廓修复与正则多边形布尔。"""
import numpy as np

from sindre_cgal import _planar_polygons  # type: ignore
from sindre_cgal import _types_std  # type: ignore


def _ring(coords):
    rows = np.asarray(coords, dtype=np.float64, order="C")
    if rows.ndim != 2 or rows.shape[1] != 2 or len(rows) < 3 or not np.isfinite(rows).all():
        raise ValueError("Expected a finite Nx2 ring with at least three vertices")
    return rows


def _regions(polygons):
    result = _types_std.VectorVectorRowMatrixXd()
    for polygon in polygons:
        rings = _types_std.VectorRowMatrixXd()
        for r in polygon:
            rings.append(_ring(r))
        result.append(rings)
    return result


def _arrays(polygons):
    return [[np.array(ring, copy=True) for ring in component] for component in polygons]


def repair_polygon(ring, *, rule="even_odd"):
    """修复自交二维轮廓，返回 [[外环, 孔, ...], ...]，不重复首点。"""
    if rule not in ("even_odd", "non_zero"):
        raise ValueError("rule must be even_odd or non_zero")
    return _arrays(_planar_polygons.repair(_ring(ring), rule == "non_zero"))


def polygon_boolean(left, right, *, operation):
    """计算两个多面域的并、交、差或异或。

    各操作数是 [[外环, 孔, ...], ...]；每个环为 Nx2 坐标。
    输出相同结构。只保留有面积的分量；只有点或边接触时交集为空。
    内部使用精确几何；返回坐标转换为 float64。
    """
    if operation not in ("union", "intersection", "difference", "xor"):
        raise ValueError("operation must be union, intersection, difference or xor")
    return _arrays(_planar_polygons.boolean(_regions(left), _regions(right), operation))


def minkowski_sum(left, right):
    """计算两个二维面域的 Minkowski 和，各输入为 [外环, 孔, ...]。

    允许凹环及孔，绕序由内部统一。输出沿用布尔的 [[外环, 孔, ...]]；
    内部精确构造，最终坐标转换为 float64。不等同于直骨架偏移。
    """
    from sindre_cgal import _minkowski_2

    return _arrays(_minkowski_2.sum(_regions([left])[0], _regions([right])[0]))


def partition_polygon(ring, *, method="convex"):
    """把无孔简单环分成凸片或 y 单调片，返回各片的原始顶点行号。

    method 可为 convex（近似凸分区）、greene（另一原生近似方法）、
    optimal_convex（最少凸片，代价较高）或 y_monotone（纵向单调）。
    输出逆时针，不新增或重复首尾顶点。
    """
    from sindre_cgal import _polygon_partition

    methods = {"y_monotone": 0, "convex": 1, "greene": 2, "optimal_convex": 3}
    if method not in methods:
        raise ValueError("Unknown polygon partition method")
    return _polygon_partition.partition(_ring(ring), methods[method])


def get_visibility_polygon(polygon, query):
    """返回查询点在带孔面域中的正则可见域，输出逆时针 Nx2 外环。

    polygon 为 [外环, 孔, ...]；允许查询在普通边或顶点上，并选择域内侧。
    域外、孔内部及存在多个域内扇区的歧义顶点会抛异常。不返回零宽射线。
    """
    from sindre_cgal import _planar_visibility

    point = np.asarray(query, dtype=np.float64)
    if point.shape != (2,):
        raise ValueError("Expected a plane query point")
    return _planar_visibility.visibility(_regions([polygon])[0], point.reshape(1,2))


def polygon_point_relation(polygons, points):
    """批量查询点相对于有限二维面域并集的位置。

    polygons 与 polygon_boolean 操作数格式相同：[[外环, 孔, ...], ...]。
    points 为有限 Nx2 坐标；支持形状为 (0, 2) 的空数组。
    返回与输入点同序的一维整数数组：内部 1，边界（包括孔边界）0，外部 -1。
    使用精确几何，不设置边界容差；被并集消除的共享边属于内部。
    """
    rows = np.asarray(points, dtype=np.float64, order="C")
    if rows.ndim != 2 or rows.shape[1] != 2 or not np.isfinite(rows).all():
        raise ValueError("Expected finite Nx2 query points")
    return _planar_polygons.point_relation(_regions(polygons), rows)
