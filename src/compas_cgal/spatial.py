"""可复用的 CGAL 三角面空间查询。"""
import numpy as np

from compas_cgal import _aabb  # type: ignore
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
