"""二维轮廓修复与正则多边形布尔。"""
import numpy as np

from compas_cgal import _planar_polygons  # type: ignore
from compas_cgal import _types_std  # type: ignore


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
    from compas_cgal import _minkowski_2

    return _arrays(_minkowski_2.sum(_regions([left])[0], _regions([right])[0]))
