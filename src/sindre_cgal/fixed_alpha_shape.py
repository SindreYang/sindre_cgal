"""以 CGAL 固定 Alpha 原生谓词维护一个可编辑的三维形状。"""

import numpy as np

from .alpha_shape import _alpha_points
from .triangulation_3 import _one_id
from .triangulation_3 import _weights


class FixedAlphaShape3D:
    """指定一次 alpha；增删站点时使用原生局部更新而不是计算完整临界谱。"""

    def __init__(self, points, alpha, *, weights=None):
        from . import _fixed_alpha_shape_3 as native

        p = _alpha_points(points, 3)
        self._alpha = float(alpha)
        self._weighted = weights is not None
        if self._weighted:
            self._native = native.WeightedFixedAlphaShape3(p, self._alpha, _weights(weights, len(p)))
        else:
            self._native = native.FixedAlphaShape3(p, self._alpha, np.empty(0, dtype=np.float64))

    @property
    def alpha(self):
        """固定的平方半径或带权幂阈值。"""
        return self._alpha

    def insert(self, point, *, weight=0):
        """插入一站点，返回不重用的原始编号；重合站点返回已有编号。"""
        p = np.asarray(point)
        if p.shape != (3,) or p.dtype.kind not in "iuf":
            raise ValueError("Expected a real XYZ point")
        return self._native.insert(np.asarray(p, dtype=np.float64), _weights(weight))

    def remove(self, vertex_id):
        """删除可见站点；保护原生带权剖分的隐藏点，不允许带权降维删除。"""
        self._native.remove(_one_id(vertex_id))

    def get_hidden_vertices(self):
        """返回当前被其他带权站点隐藏的原始编号。"""
        return self._native.get_hidden_vertices()

    def get_shape(self, *, regularized=True):
        """返回 (实体四面体, 朝外边界, 奇异面, 奇异边, 奇异顶点)。

        非加权删除若使剖分低于三维，结果为空。默认只返回实体及边界。
        """
        return self._native.get_shape(bool(regularized))
