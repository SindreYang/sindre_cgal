"""二维/三维点的空间重排。"""
import numpy as np


def get_spatial_sort_order(points, *, method="hilbert", pivot="median"):
    """返回原始点的行号排列；不改变坐标，重复行、退化轴均可保留。

    `hilbert` 用于相邻空间打包；`multiscale` 用于后续递增式几何处理，
    对多尺度前缀分开排序，整体不保证每对相邻点靠近。pivot 可选
    点数中位 `median` 或包围域坐标中点 `middle`。相等位置不保证稳定顺序。
    """
    from ._spatial_sorting import get_order

    if not isinstance(method, str) or method not in ("hilbert", "multiscale"):
        raise ValueError("Unknown spatial sorting method")
    if not isinstance(pivot, str) or pivot not in ("median", "middle"):
        raise ValueError("Unknown Hilbert pivot policy")
    rows = np.asarray(points, dtype=np.float64, order="C")
    if rows.ndim != 2 or rows.shape[1] not in (2, 3):
        raise ValueError("Expected Nx2 or Nx3 points")
    return get_order(rows, method == "multiscale", pivot == "middle")
