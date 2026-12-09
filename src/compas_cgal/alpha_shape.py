"""二维点集 Alpha Shape，不等同于 Alpha Wrap 重建。"""

import numpy as np

from ._alpha_shape_2 import AlphaShape2

__all__ = ["AlphaShape2D"]


class AlphaShape2D:
    """对互不重复且不共线的 (N,2) 点集建立可复用的 Alpha Shape 查询。"""

    def __init__(self, points):
        self._native = AlphaShape2(np.asarray(points, dtype=np.float64, order="C"))

    def get_shape(self, alpha, *, regularized=True):
        """返回 (faces, boundary_edges, singular_edges, isolated_vertices)。

        alpha 为非负平方半径，所有索引指向原点集。默认只保留有面
        的部分；regularized=False 同时返回无邻接面的边和孤立点。
        正常边界边与奇异边均为无向顶点索引对。
        """
        return self._native.get_shape(float(alpha), bool(regularized))

    def get_critical_alphas(self):
        """返回原生 Alpha 谱的 float64 近似值，用于选取尺度。"""
        return self._native.get_critical_alphas()
