"""动态二维点集的闭域、点位和近邻查询。"""

import numpy as np


def _points(values):
    """统一将坐标转换为 Nx2 浮点数组。"""
    points = np.asarray(values, dtype=np.float64, order="C")
    if points.ndim != 2 or points.shape[1] != 2:
        raise ValueError("Expected points with shape (N,2)")
    return points


def _single_point(value):
    point = np.asarray(value, dtype=np.float64, order="C")
    if point.shape != (2,):
        raise ValueError("Expected one 2D query point")
    return point.reshape(1, 2)


def _nonnegative_id(value, name):
    if (not isinstance(value, (int, np.integer)) or isinstance(value, (bool, np.bool_))
            or not 0 <= value <= np.iinfo(np.int32).max):
        raise ValueError(f"{name} must be a nonnegative int32 integer")
    return int(value)


class PlanarPointSet:
    """管理二维点并重复查询闭域、精确点位及原生近邻。

    输入为有限 (N,2) 坐标，允许为空。重合坐标共用一个几何顶点，
    命中时返回它的全部有效行号。原始编号从 0 开始，插入分配新编号，
    删除不重排其余编号。输入数组不改变，删除标记随对象保留。
    """

    def __init__(self, points):
        from sindre_cgal import _planar_point_set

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

    def get_points_in_circle(self, center, radius):
        """返回闭圆内的排序 int32 行号；零半径等价于精确查找圆心。"""
        return self._tree.get_points_in_circle(_single_point(center), float(radius))

    def get_point_ids(self, point):
        """返回与坐标精确相等的全部有效编号，不作容差吸附。"""
        return self._tree.get_point_ids(_single_point(point))

    def get_nearest_point(self, point):
        """查任意二维坐标的最近几何点并返回其全部编号；平距择一。"""
        return self._tree.get_nearest_point(_single_point(point))

    def get_nearest_site(self, point_id):
        """查指定有效编号之外的最近几何点，不计查询点的重复编号。"""
        return self._tree.get_nearest_site(_nonnegative_id(point_id, "point_id"))

    def get_k_nearest_points(self, point, k):
        """返回 (offsets, ids)，每组是一个最近几何点的全部有效编号。

        k 统计几何点而非重合编号，查询点若已存在则计入；组内编号递增。
        同距次序不保证，k 不小于点数时按原生顺序返回全体，不保证排序。
        """
        return self._tree.get_k_nearest_points(_single_point(point), _nonnegative_id(k, "k"))

    def get_k_nearest_sites(self, point_id, k):
        """按已有有效编号查 k 个近邻，计入查询点本身；返回分组 CSR。"""
        return self._tree.get_k_nearest_sites(
            _nonnegative_id(point_id, "point_id"), _nonnegative_id(k, "k"),
        )
