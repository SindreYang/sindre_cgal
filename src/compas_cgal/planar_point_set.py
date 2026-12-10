"""动态二维点集范围查询。"""

import numpy as np


def _points(values):
    """统一将坐标转换为 Nx2 浮点数组。"""
    points = np.asarray(values, dtype=np.float64, order="C")
    if points.ndim != 2 or points.shape[1] != 2:
        raise ValueError("Expected points with shape (N,2)")
    return points


class PlanarPointSet:
    """管理二维点并重复查询闭三角形与轴对齐矩形。

    输入为有限 (N,2) 坐标，允许为空。重合坐标共用一个几何顶点，
    命中时返回它的全部有效行号。原始编号从 0 开始，插入分配新编号，
    删除不重排其余编号。输入数组不改变，删除标记随对象保留。
    """

    def __init__(self, points):
        from compas_cgal import _planar_point_set

        self._tree = _planar_point_set.PlanarPointSet(_points(points))

    def insert(self, points):
        """插入 (M,2) 坐标，返回 M 个新分配的 int32 行号。"""
        return self._tree.insert(_points(points))

    def remove(self, ids):
        """删除一维整数编号数组；重复、未知或已删除的编号均拒绝。"""
        rows = np.asarray(ids)
        if (rows.ndim != 1 or (rows.size and (rows.dtype.kind not in "iu"
                or rows.min() < 0 or rows.max() > np.iinfo(np.int32).max))):
            raise ValueError("Expected a one-dimensional integer point ID array")
        self._tree.remove(np.asarray(rows, dtype=np.int32, order="C"))

    def get_points_in_triangle(self, corners):
        """返回 (3,2) 非退化三角形内的排序 int32 行号，包含边界，允许任一绕序。"""
        return self._tree.get_points_in_triangle(_points(corners))

    def get_points_in_box(self, lower, upper):
        """返回正面积轴对齐矩形内的排序 int32 行号，包含边界。"""
        return self._tree.get_points_in_box(_points([lower, upper]))
