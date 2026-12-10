"""平面 Theta 和 Yao 稀疏图。"""
from operator import index

import numpy as np

from sindre_cgal import _cone_graphs as _native


def get_cone_graph(points, *, method="theta", cones=6, direction=(1, 0), selection="all"):
    """返回 (原始点行号的无向边 Mx2, 欧氏边长 M)。

    direction 是第一条锥的边界方向；selection 选全部、偶数或奇数扇区。
    边端点归一化为小行号在前，按行号排序且不重复。重合点不接受。
    """
    if method not in ("theta", "yao"):
        raise ValueError("method must be theta or yao")
    subsets = {"even": 0, "odd": 1, "all": 2}
    if selection not in subsets:
        raise ValueError("selection must be all, even or odd")
    cones = index(cones)
    if not 2 <= cones <= 4096:
        raise ValueError("Expected between 2 and 4096 cones")
    axis = np.asarray(direction, dtype=np.float64)
    if axis.shape != (2,):
        raise ValueError("Expected a two-component direction")
    return _native.make_graph(
        np.asarray(points, dtype=np.float64, order="C"), cones, axis.reshape(1, 2),
        subsets[selection], method == "yao",
    )
