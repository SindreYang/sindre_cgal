"""持久凸包距离与精确齐次见证。"""
from fractions import Fraction

import numpy as np


def _points(points, *, single=False):
    if points is None:
        return np.empty((0, 0), dtype=np.float64)
    array = np.asarray(points, dtype=np.float64, order="C")
    if array.ndim == 1 and not len(array):
        return np.empty((0, 0), dtype=np.float64)
    if single and array.ndim == 1:
        array = array.reshape(1, -1)
    if array.ndim != 2:
        raise ValueError("Expected an NxD point array")
    return array


def _fraction(pair):
    return Fraction(int(pair[0],16), int(pair[1],16))


class ConvexHullDistance:
    """保存两组同维点，允许为空。查询为空的凸包时不构造伪见证点。

    增删后的结果使用 CGAL 原生多面体距离重新求解；不保证 warm-start。
    支持 1..64 维，左右合计不超过 10000 个点。追加保留原行号，替换一
    侧从零重新编号。有限输入统一转换为二进制 float64。
    """

    def __init__(self, left=None, right=None):
        from sindre_cgal import _convex_distance

        self._native = _convex_distance.State()
        if left is not None or right is not None:
            self.set_points(left,right)

    def set_points(self,left,right):
        """一次替换双方；可改变维度或将任何一侧清空（None）。"""
        self._native.set_points(_points(left),_points(right))

    def set_left(self,points):
        """替换左侧，保持右侧。"""
        self._native.change_side(_points(points),True,False)

    def set_right(self,points):
        """替换右侧，保持左侧。"""
        self._native.change_side(_points(points),False,False)

    def insert_left(self,points):
        """追加一个点或一组点到左侧。"""
        self._native.change_side(_points(points,single=True),True,True)

    def insert_right(self,points):
        """追加一个点或一组点到右侧。"""
        self._native.change_side(_points(points,single=True),False,True)

    def get_diagnostics(self):
        """返回有效性、维数和点数；两侧皆空时 ambient_dimension=-1。"""
        dimension,left,right,support_left,support_right,degenerate,valid = self._native.diagnostics()
        return {
            "ambient_dimension": dimension, "left_count": left, "right_count": right,
            "left_support_count": support_left, "right_support_count": support_right,
            "degenerate": degenerate, "valid": valid,
        }

    def get_exact_result(self):
        """空凸包返回 None；否则返回精确平方距离、齐次见证、两侧支撑下标。

        齐次见证 [n0,...,nD-1,w] 的坐标是 ni/w。其尺度由 CGAL 决定；
        下标对应当前各侧输入。全为原始求解结果，不经浮点回转。
        """
        answer = self._native.exact_result()
        if answer is None:
            return None
        distance, left, right, indices_left, indices_right = answer
        return {
            "squared_distance": _fraction(distance),
            "left_homogeneous": tuple(map(_fraction,left)),
            "right_homogeneous": tuple(map(_fraction,right)),
            "left_support_indices": tuple(indices_left),
            "right_support_indices": tuple(indices_right),
        }


def get_exact_convex_hull_distance(left,right):
    """一步取精确凸包平方距离和见证。非精确默认 API 保持原状。"""
    return ConvexHullDistance(left,right).get_exact_result()
