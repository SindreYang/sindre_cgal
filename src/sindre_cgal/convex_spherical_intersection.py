"""在同一开放半球内，用 Nef_S2 计算两个闭凸球面区域的精确交集。"""

from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray


class ConvexSphericalIntersection(NamedTuple):
    """精确的原始整数射线以及供数值计算使用的近似单位向量。"""

    exact_directions: NDArray[np.object_]
    unit_directions: NDArray[np.float64]


def intersect_convex_spherical_polygons(left, right):
    """求单位球上两个严格凸闭多边形的全维交集。

    两组 (N,3) float64 方向都必须位于开放的 z>0 半球内，每组 3–32 个
    方向。按从外侧看逆时针、有向最短大圆弧连接，不重复首点或共线边。
    输入方向不必归一化；它们按 float64 坐标的精确二进制值解释。
    返回沿原生交集边界有序的最简整数射线 (Python int object 数组)
    及对应 float64 近似单位向量。没有交集时两数组均为 (0,3)；
    只在边或顶点接触时抛出 ValueError，而不是把接触误报为空。
    仅支持单次凸交集；不支持任意布尔链、非凸、补集、开边或孤点。
    CGAL 原生结果若与独立精确验证不一致，则抛出 RuntimeError。
    """
    from ._convex_spherical_intersection import intersect

    a = np.asarray(left, dtype=np.float64, order="C")
    b = np.asarray(right, dtype=np.float64, order="C")
    if a.ndim != 2 or b.ndim != 2 or a.shape[1] != 3 or b.shape[1] != 3:
        raise ValueError("Expected two Nx3 and Mx3 arrays of spherical directions")
    exact = np.asarray([[int(x) for x in row] for row in intersect(a, b)], dtype=object).reshape(-1, 3)
    unit = np.empty(exact.shape, dtype=np.float64)
    for i, row in enumerate(exact):
        largest = max(map(abs, row))
        scaled = np.asarray([x / largest for x in row], dtype=np.float64)
        unit[i] = scaled / np.linalg.norm(scaled)
    return ConvexSphericalIntersection(exact, unit)
