"""CGAL Number_types 点对距离的认证区间与精确阈值比较。"""

import numpy as np


def _point_pairs(left, right):
    """统一二维、三维点对的批形状和坐标类型。"""
    a = np.asarray(left, dtype=np.float64, order="C")
    b = np.asarray(right, dtype=np.float64, order="C")
    if a.shape != b.shape or a.ndim == 0 or a.shape[-1] not in (2, 3):
        raise ValueError("Expected matching (...,2) or (...,3) point arrays")
    return a.reshape(-1, a.shape[-1]), b.reshape(-1, b.shape[-1]), a.shape[:-1]


def get_point_distance_bounds(left, right):
    """返回逐点欧氏距离的最窄 float64 闭区间 [..., 2]，与坐标同单位。

    输入形状一致，最后一维为 2 或 3，点坐标必须有限。结果基于输入
    转为 float64 后的精确二进制数。距离可精确表示时两个端点相等，
    否则端点为相邻可表示数。超出有限范围时返回 [最大有限值, +inf]。
    """
    from ._point_distance_bounds import get_bounds

    a, b, shape = _point_pairs(left, right)
    return get_bounds(a, b).reshape((*shape, 2))


def compare_point_distances(left, right, radius):
    """精确比较逐点欧氏距离与有限非负半径，返回 int8 的 -1、0、+1。

    半径可为标量或与点对批形状完全相同的数组。通过精确平方比较，
    不把浮点舍入到同一值的不同距离误判为相等。
    """
    from ._point_distance_bounds import compare_distances

    a, b, shape = _point_pairs(left, right)
    r = np.asarray(radius, dtype=np.float64, order="C")
    if r.ndim != 0 and r.shape != shape:
        raise ValueError("Expected a scalar radius or one radius per point pair")
    return compare_distances(a, b, r.reshape(-1)).reshape(shape)
