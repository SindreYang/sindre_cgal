"""在半开周期格中构造真正的 CGAL 二维和三维 Alpha 形状。"""

from typing import NamedTuple

import numpy as np

from .alpha_shape import _alpha_points
from .periodic_triangulation import _point
from .periodic_triangulation import _unpack
from .triangulation_3 import _weights


class PeriodicAlphaResult2D(NamedTuple):
    """二维形状的面、边界、奇异边 (ID, 周期偏移) 与孤立点 ID。"""

    faces: tuple
    boundary: tuple
    singular_edges: tuple
    isolated_vertices: np.ndarray


class PeriodicAlphaResult3D(NamedTuple):
    """三维形状的胞元、边界、奇异面和边 (ID, 周期偏移) 与孤立点 ID。"""

    cells: tuple
    boundary: tuple
    singular_faces: tuple
    singular_edges: tuple
    isolated_vertices: np.ndarray


class PeriodicAlphaShape2D:
    """在半开正方形周期域构建无权 Alpha 形状，保持原数据行号。"""

    def __init__(self, points, *, period=1.0, origin=None):
        from ._periodic_alpha_shape_2 import PeriodicAlphaShape2

        lo = _point(np.zeros(2) if origin is None else origin, 2)
        self._native = PeriodicAlphaShape2(_alpha_points(points, 2), lo, float(period))

    def get_shape(self, alpha, *, regularized=True):
        """返回唯一周期单纯形；展开坐标为输入坐标加整数偏移乘周期。"""
        faces, boundary, singular, isolated = self._native.get_shape(float(alpha), bool(regularized))
        return PeriodicAlphaResult2D(_unpack(faces, 2), _unpack(boundary, 2), _unpack(singular, 2), isolated)

    def get_critical_alphas(self):
        """返回原生临界谱的 float64 预览，单位是输入坐标单位的平方。"""
        return self._native.get_critical_alphas()


class PeriodicAlphaShape3D:
    """在半开立方体格中选择无权或正则周期剖分，保留真正跨缝拓扑。"""

    def __init__(self, points, *, period=1.0, origin=None, weights=None):
        from . import _periodic_alpha_shape_3 as native

        lo = _point(np.zeros(3) if origin is None else origin, 3)
        p = _alpha_points(points, 3)
        if weights is None:
            self._native = native.PeriodicAlphaShape3(p, lo, float(period), np.empty(0, dtype=np.float64))
        else:
            self._native = native.WeightedPeriodicAlphaShape3(p, lo, float(period), _weights(weights, len(p)))

    def get_shape(self, alpha, *, regularized=True):
        """返回唯一周期胞元及低维 Alpha 边界，周期偏移与各角一一对应。"""
        cells, boundary, facets, edges, isolated = self._native.get_shape(float(alpha), bool(regularized))
        return PeriodicAlphaResult3D(
            _unpack(cells, 3), _unpack(boundary, 3), _unpack(facets, 3), _unpack(edges, 3), isolated,
        )

    def get_hidden_vertices(self):
        """返回未进入原生正则周期剖分的原始站点号。"""
        return self._native.get_hidden_vertices()

    def get_critical_alphas(self):
        """返回原生临界谱的 float64 预览，坐标整体放大时按平方比例变化。"""
        return self._native.get_critical_alphas()
