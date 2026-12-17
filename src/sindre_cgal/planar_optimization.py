"""平面点集的内接和避障几何优化。"""
from operator import index

import numpy as np

from sindre_cgal import _inscribed_areas as _native


def get_maximum_inscribed_polygon(points, k, *, objective="area"):
    """返回凸包上面积或周长最大的 k 边形，有序输出原始点行号。

    重合点采用首次出现的行号。面积用精确内核，周长用浮点距离，
    并列最优不保证选择固定解。k 不超过凸包顶点数，面积至少为 3；
    周长允许 k=2，返回最远的两点（两点多边形的周长为距离的两倍）。
    """
    if objective not in ("area", "perimeter"):
        raise ValueError("objective must be area or perimeter")
    k = index(k)
    if not (2 if objective == "perimeter" else 3) <= k <= np.iinfo(np.int32).max:
        raise ValueError("k must be int32-compatible and at least two for perimeter or three for area")
    return _native.optimize(np.asarray(points, dtype=np.float64, order="C"), k, objective == "perimeter")


def get_largest_empty_rectangle(points, bounds):
    """返回给定轴对齐区域内最大的轴对齐空矩形，点可落在边界上。

    bounds 和结果均为 [[xmin, ymin], [xmax, ymax]]，拒绝域外输入点。
    空点集用 shape=(0, 2) 的数组，返回整个区域。
    """
    return _native.empty_rectangle(
        np.asarray(points, dtype=np.float64, order="C"),
        np.asarray(bounds, dtype=np.float64, order="C"),
    )



class EmptyRectangle2:
    """固定轴对齐边界内可动态更新的最大空矩形。

    复用原生 CGAL 动态数据结构，仅存储严格在包围盒内部的障碍点。
    get_points 和 get_largest_rectangle 的结果都是独立快照。
    """

    def __init__(self, bounds):
        self._native = _native.EmptyRectangleState(np.asarray(bounds, dtype=np.float64, order="C"))

    @staticmethod
    def _xy(point):
        p = np.asarray(point, dtype=np.float64)
        if p.shape != (2,) or not np.isfinite(p).all():
            raise ValueError("Expected a finite 2D obstacle point")
        return p

    def insert(self, point):
        """插入一个障碍点，重复点/边界点返回 False，域外点报错。"""
        return self._native.insert(*self._xy(point))

    def remove(self, point):
        """移除一个障碍点，未存储的点返回 False。"""
        return self._native.remove(*self._xy(point))

    def clear(self):
        """清空障碍点，保留包围盒。"""
        self._native.clear()

    def get_points(self):
        """返回当下的障碍点，按原生 x/y 字典序排列。"""
        return self._native.points()

    def get_largest_rectangle(self, *, return_support=False):
        """返回最大空矩形及可选的左、下、右、上四个原生支撑点。

        边贴包围盒时，其支撑位置可以是包围盒哨兵而不在输入点中；
        支撑点各有一个坐标落在对应矩形边上，不是四个矩形角点。
        """
        if not isinstance(return_support, (bool, np.bool_)):
            raise TypeError("return_support must be a boolean")
        return self._native.with_support() if return_support else self._native.get()
