"""精确三维凸包、原生极值及凸集相交；默认点集凸包接口不变。"""

from typing import NamedTuple

import numpy as np


def _coordinates(values):
    rows = np.asarray(values)
    if rows.ndim != 2 or rows.shape[1] != 3 or rows.dtype.kind not in "iuf":
        raise ValueError("Expected real (N,3) coordinates")
    return np.asarray(rows, dtype=np.float64, order="C")


def _triangles(values):
    rows = np.asarray(values)
    if (rows.ndim != 2 or rows.shape[1] != 3 or rows.dtype.kind not in "iu"
            or (rows.size and (rows.min() < 0 or rows.max() >= np.iinfo(np.int32).max))):
        raise ValueError("Expected (M,3) nonnegative int32 triangle indices")
    return np.asarray(rows, dtype=np.int32, order="C")


class ConvexHull3(NamedTuple):
    """类别、原始输入顶点编号及引用这些编号位置的局部三角面。"""

    kind: str
    vertex_indices: np.ndarray
    faces: np.ndarray


def get_convex_hull_3(points, *, method="mesh"):
    """计算原生三维凸包的低维或全维结果。

    method 为 mesh（原生面图）、typed（CGAL Object 类型分派）、indexed_soup
    （原生索引三角面汤）。点和线段有极值顶点但无面；共面输入是开口三角片，
    不伪装为体积。重合坐标保留输入的首次行号。faces 引用 vertex_indices。
    """
    from . import _convex_hull_3

    if not isinstance(method, str):
        raise TypeError("Expected a convex hull method name")
    return ConvexHull3(*_convex_hull_3.get_hull(_coordinates(points), method))


def get_convex_hull_vertex_indices(points):
    """使用原生属性图适配器返回输入极值顶点编号，不承诺顺序。"""
    from . import _convex_hull_3

    return _convex_hull_3.get_extreme_indices(_coordinates(points))


def get_extreme_point_indices(points, directions):
    """每个非零方向返回点集上原生极值点原行号，并列不保证选哪一点。"""
    from . import _convex_hull_3

    return _convex_hull_3.get_support_indices(_coordinates(points), _coordinates(directions))


def get_extreme_vertex_indices(points, faces, directions):
    """在闭合、朝外的凸面图上按非零方向直接查询原生极值顶点。"""
    from . import _convex_hull_3

    return _convex_hull_3.get_surface_support_indices(
        _coordinates(points), _triangles(faces), _coordinates(directions),
    )


def is_strongly_convex_surface(points, faces):
    """判断连通、无孔三角闭壳是否满足原生三维强凸性。"""
    from . import _convex_hull_3

    return _convex_hull_3.is_strongly_convex_surface(_coordinates(points), _triangles(faces))


def convex_hulls_intersect(left, right, *, left_faces=None, right_faces=None):
    """判断两个闭凸集是否相交，相切算相交。

    不给面时直接查询两组点的凸包，允许低维与空点集。给面时两侧都必须
    是连通且朝外的凸三角闭壳；不会静默对非凸输入求凸包代替。
    """
    from . import _convex_hull_3

    a, b = _coordinates(left), _coordinates(right)
    if left_faces is None and right_faces is None:
        return _convex_hull_3.intersects_points(a, b)
    if left_faces is None or right_faces is None:
        raise ValueError("Provide both convex surfaces or neither")
    return _convex_hull_3.intersects_meshes(a, _triangles(left_faces), b, _triangles(right_faces))


class ConvexHullHierarchy:
    """可复用的原生三维凸包层级，输入必须张成体积。"""

    def __init__(self, points):
        from ._convex_hull_3 import ConvexHullHierarchy as Native

        self._native = Native(_coordinates(points))

    def intersects(self, other):
        """返回闭凸集相交关系，不重新构建凸包层级。"""
        if not isinstance(other, ConvexHullHierarchy):
            raise TypeError("Expected a ConvexHullHierarchy")
        return self._native.intersects(other._native)

    def get_support_indices(self, directions):
        """返回每个查询方向的极值顶点原始编号。"""
        return self._native.get_support_indices(_coordinates(directions))
