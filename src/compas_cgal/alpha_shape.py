"""二维及三维点集 Alpha Shape，不等同于 Alpha Wrap 重建。"""

import numpy as np

__all__ = ["AlphaShape2D", "AlphaShape3D"]


class AlphaShape2D:
    """对互不重复且不共线的 (N,2) 点集建立可复用的 Alpha Shape 查询。"""

    def __init__(self, points):
        from ._alpha_shape_2 import AlphaShape2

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


class AlphaShape3D:
    """为非共面的 (N,3) 点集建立可复用的三维 Alpha Shape。

    weights 为可选的 (N,) 有限幂权重，单位是坐标单位的平方。未提供时
    使用原有非加权模式；不同点不能有相同的 XYZ 坐标。
    """

    def __init__(self, points, *, weights=None):
        P = np.asarray(points, dtype=np.float64, order="C")
        if weights is None:
            from ._alpha_shape_3 import AlphaShape3

            self._native = AlphaShape3(P)
        else:
            from ._weighted_alpha_shape_3 import WeightedAlphaShape3

            w = np.asarray(weights, dtype=np.float64, order="C")
            if w.ndim != 1:
                raise ValueError("Expected a one-dimensional array of weights")
            self._native = WeightedAlphaShape3(P, w)

    def get_hidden_vertices(self):
        """返回被其他权重点遮蔽而未进入剖分的输入行号；非加权为空。"""
        return self._native.get_hidden_vertices()

    def get_shape(self, alpha, *, regularized=True):
        """返回体四面体、朝外边界面、奇异面、奇异边和孤立点索引。

        非加权 alpha 为非负平方半径；加权 alpha 为可带符号的幂阈值。
        所有索引指向原点集。默认只形成含体
        单元的部分，regularized=False 同时返回低维奇异分量。
        奇异面无方向，该算法不做补洞或制造级网格修复。
        """
        return self._native.get_shape(float(alpha), bool(regularized))

    def get_critical_alphas(self):
        """返回原生 Alpha 谱的 float64 近似值，用于选取尺度。"""
        return self._native.get_critical_alphas()
