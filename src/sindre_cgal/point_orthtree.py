"""点集的自适应轴对齐空间分区。"""

from operator import index

import numpy as np


def partition_points(points, *, max_depth=10, max_points=20):
    """按格子容量构建四叉树/八叉树，返回 (bounds, parent, children, point_leaf)。

    points 为 (N,D) 有限坐标数组，D 为 2 或 3。基于坐标极值构造根格。
    bounds 为 (M,2,D) float64 格子最小角/最大角，而非节点内容的包围盒。
    parent 为 (M,) 父节点索引，根的父索引是 -1；children 为 (M,2**D)
    子节点索引，叶节点全为 -1。子序号第 d 位区分第 d 轴的低侧/高侧；
    恰落在分割面上的点进入高侧。空子格也保留。

    point_leaf 是按原始输入行排列的 (N,) 叶节点索引。所有索引均为 int32。
    max_points 为期望的叶容量；达到 max_depth 或只剩重合坐标时可超出。
    max_depth 为 0 至 30（0 仅根格）。空点集返回空数组，且不构造根格。
    以 float64 输入的精确值分割，再将格边界转换为 float64；极近边界可能
    转为相同值，以 point_leaf 为实际分配依据。不会修改输入点集。
    """
    from sindre_cgal import _point_orthtree

    p = np.asarray(points, dtype=np.float64, order="C")
    if p.ndim != 2 or p.shape[1] not in (2, 3):
        raise ValueError("Expected Nx2 or Nx3 points")
    depth, bucket = index(max_depth), index(max_points)
    if (isinstance(max_depth, (bool, np.bool_)) or isinstance(max_points, (bool, np.bool_))
            or not 0 <= depth <= 30 or not 1 <= bucket <= np.iinfo(np.int32).max):
        raise ValueError("Expected depth in [0,30] and a positive int32 bucket size")
    bounds, parent, children, point_leaf = _point_orthtree.build(p, depth, bucket)
    return bounds.reshape(len(bounds), 2, p.shape[1]), parent, children, point_leaf
