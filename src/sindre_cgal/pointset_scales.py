"""二维／三维点集的采样间距及采样尺度。"""
from operator import index

import numpy as np


def _array(points):
    x = np.asarray(points, dtype=np.float64, order="C")
    if x.ndim != 2 or x.shape[1] not in (2, 3):
        raise ValueError("Expected Nx2 or Nx3 points")
    return x


def get_average_point_spacing(points, neighbors=6):
    """返回 CGAL 的全局平均欧氏邻距，单位与坐标相同。"""
    from ._pointset_scales import average_spacing

    return average_spacing(_array(points), index(neighbors))


def get_local_point_scales(points, queries=None):
    """返回查询位置的 (估计邻居数, 局部半径) 原生 CGAL 数组。

    输入至少六个不同样点。未指定 queries 时按原始样点行序输出。
    估计依据多尺度分布而非单纯固定 k。半径使用原坐标的长度单位。
    """
    from ._pointset_scales import local_scales

    p = _array(points)
    return local_scales(p, p if queries is None else _array(queries))



def get_global_point_scales(points):
    """返回 (全局邻居数, 全局半径)，单位分别为点数和原坐标长度。

    至少六个不同的 2D/3D 点；CGAL 分别取各样点局部尺度排序后的
    中间秩（偶数时取靠右中位，不求两个中位的均值）。
    """
    from ._pointset_scales import global_scales

    return global_scales(_array(points))
