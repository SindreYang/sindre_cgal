"""可复用的 CGAL 三角面空间查询。"""
import operator

import numpy as np

from compas_cgal import _aabb  # type: ignore
from compas_cgal import _point_search  # type: ignore
from compas_cgal.repair import _validate


def _query_points(points):
    """转换坐标并拒绝错误形状和非有限输入。"""
    v = np.asarray(points, dtype=np.float64, order="C")
    if v.ndim != 2 or v.shape[1] != 3 or not np.isfinite(v).all():
        raise ValueError("query points must be finite and have shape (N, 3)")
    return v


class TriangleAABBTree:
    """复制三角形数据并建立 AABB 树，可重复查询，允许开口网格。

    不接受退化三角形；面号按原始输入顺序返回。坐标使用输入单位。
    """

    def __init__(self, vertices, faces):
        self._tree = _aabb.TriangleAABBTree(*_validate(vertices, faces))

    def get_closest_points(self, points):
        """返回最近点 (N,3)、面号 (N,) 和平方距离 (N,)；等距时不保证选中哪一面。"""
        return self._tree.closest(_query_points(points))

    def get_segment_intersections(self, start, end):
        """返回逐线段的相交面号列表，包含接触，不返回交点或内部判定。"""
        return self._tree.intersected_faces(_query_points(start), _query_points(end))


class PointKDTree:
    """索引三维离散样本，支持多次查询，重复坐标保留各自的原点号。"""

    def __init__(self, points):
        self._index = _point_search.PointKDTree(_query_points(points))

    def get_neighbors(self, points, k, *, farthest=False):
        """批量返回邻居索引和平方距离；并列时按原点号排序。"""
        k = operator.index(k)
        if not 0 <= k <= np.iinfo(np.int32).max:
            raise ValueError("k must be a non-negative 32-bit count")
        return self._index.neighbors(_query_points(points), k, farthest)

    def get_points_in_radius(self, center, radius):
        """返回闭球内的原点索引，按原输入顺序排列。"""
        center = np.asarray(center)
        if center.shape != (3,):
            raise ValueError("Expected a three-coordinate center")
        return self._index.radius(_query_points(center[None, :]), float(radius)).reshape(-1)

    def get_points_in_box(self, lower, upper):
        """返回闭合轴对齐盒内的原点索引，按原输入顺序排列。"""
        return self._index.box(_query_points([lower, upper])).reshape(-1)
