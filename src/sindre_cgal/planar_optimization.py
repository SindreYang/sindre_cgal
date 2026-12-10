"""平面点集的内接和避障几何优化。"""
from operator import index

import numpy as np

from sindre_cgal import _inscribed_areas as _native


def get_maximum_inscribed_polygon(points, k, *, objective="area"):
    """返回凸包上面积或周长最大的 k 边形，有序输出原始点行号。

    重合点采用首次出现的行号。面积用精确内核，周长用浮点距离，
    并列最优不保证选择固定解。k 至少为 3，且不超过凸包顶点数。
    """
    if objective not in ("area", "perimeter"):
        raise ValueError("objective must be area or perimeter")
    k = index(k)
    if not 3 <= k <= np.iinfo(np.int32).max:
        raise ValueError("k must be an int32-compatible integer of at least three")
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
