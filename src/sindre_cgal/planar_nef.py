"""保留开边界、边、点和无界区域的精确二维集合。"""
from fractions import Fraction

import numpy as np


def _rows(values):
    x = np.asarray(values, dtype=np.float64, order="C")
    if x.ndim != 2 or x.shape[1] != 2:
        raise ValueError("Expected an Nx2 array")
    return x


def _flag(flag):
    if not isinstance(flag, (bool, np.bool_)):
        raise TypeError("closed must be a boolean")
    return bool(flag)


def _xy(values):
    p = np.asarray(values, dtype=np.float64)
    if p.shape != (2,) or not np.isfinite(p).all():
        raise ValueError("Expected a finite two-dimensional coordinate")
    return p


def _exact_xy(values):
    return tuple(map(Fraction, values))


class PlanarNefSet:
    """可组合的精确平面集合，提供数组构造、集合运算及查询。

    &、|、-、^ 和 ~ 分别为交、并、差、对称差和补。不做正则化，
    不自动删除孤立边/点。边界开闭跟随实际集合；本接口不输出网格。
    """
    def __init__(self, native):
        self._native = native

    @classmethod
    def from_polygon(cls, vertices, *, closed=True):
        """从简单无洞多边形构造，允许任意绕序与首尾重复。"""
        from ._planar_nef import PlanarNef

        return cls(PlanarNef.polygon(_rows(vertices), _flag(closed)))

    @classmethod
    def empty(cls):
        """构造空集。"""
        from ._planar_nef import PlanarNef

        return cls(PlanarNef.content(False))

    @classmethod
    def plane(cls):
        """构造整个二维平面。"""
        from ._planar_nef import PlanarNef

        return cls(PlanarNef.content(True))

    @classmethod
    def from_point(cls, point):
        """用一个坐标构造仅包含该点的闭集合。"""
        from ._planar_nef import PlanarNef

        return cls(PlanarNef.degenerate(_xy(point)[None, :], 1))

    @classmethod
    def from_segment(cls, endpoints):
        """用两个不同端点构造闭线段。"""
        from ._planar_nef import PlanarNef

        return cls(PlanarNef.degenerate(_rows(endpoints), 2))

    @classmethod
    def from_polygons(cls, polygons):
        """通过 CGAL POLYGONS/JOIN 构造多个闭简单环，不做奇偶填充。"""
        from ._planar_nef import PlanarNef

        return cls(PlanarNef.collection([_rows(p) for p in polygons], True))

    @classmethod
    def from_polylines(cls, polylines):
        """通过 CGAL POLYLINES 构造折线覆盖，允许相交或单点折线。"""
        from ._planar_nef import PlanarNef

        return cls(PlanarNef.collection([_rows(p) for p in polylines], False))

    @classmethod
    def from_halfplane(cls, coefficients, *, closed=True):
        """a*x+b*y+c >= 0 或 > 0 一侧的无界集合。"""
        from ._planar_nef import PlanarNef

        co = np.asarray(coefficients, dtype=np.float64)
        if co.shape != (3,):
            raise ValueError("Expected half-plane coefficients (a,b,c)")
        return cls(PlanarNef.halfplane(*co, _flag(closed)))

    def is_empty(self):
        """判断集合是否为空，孤立点或线段仍算非空。"""
        return self._native.is_empty()

    def is_plane(self):
        """判断集合是否包含整个平面，排除任一点即返回 False。"""
        return self._native.is_plane()

    def contains(self, points):
        """按集合而非其闭包判断，返回逐行布尔值。"""
        return self._native.contains(_rows(points)).astype(bool, copy=False)

    def _op(self, other, op):
        if not isinstance(other, PlanarNefSet):
            return NotImplemented
        return PlanarNefSet(self._native.operation(other._native, op))

    def _relation(self, other, op):
        if not isinstance(other, PlanarNefSet):
            return NotImplemented
        return self._native.relation(other._native, op)

    def __eq__(self, other):
        return self._relation(other, 0)

    def __le__(self, other):
        return self._relation(other, 1)

    def __lt__(self, other):
        return self._relation(other, 2)

    def __ge__(self, other):
        if not isinstance(other, PlanarNefSet):
            return NotImplemented
        return other._relation(self, 1)

    def __gt__(self, other):
        if not isinstance(other, PlanarNefSet):
            return NotImplemented
        return other._relation(self, 2)

    def get_location(self, point):
        """返回 (拓扑类型, 编号, 是否属于集合)，不是最近坐标。"""
        return self._native.locate(*_xy(point))

    def get_ray_hit(self, origin, direction, *, boundary=False):
        """返回最近拓扑单元或 None；边界模式可命中未选中的边/点。"""
        if not isinstance(boundary, (bool, np.bool_)):
            raise TypeError("boundary must be a boolean")
        return self._native.ray(*_xy(origin), *_xy(direction), bool(boundary))

    def get_topology(self):
        """导出带标记、帧及邻接关系的快照；坐标/帧射线为精确 Fraction。"""
        topology = self._native.topology()
        for vertex in topology["vertices"]:
            if vertex["point"] is not None:
                vertex["point"] = _exact_xy(vertex["point"])
            else:
                vertex["frame_ray"] = tuple(map(_exact_xy, vertex["frame_ray"]))
        return topology

    def __and__(self, other):
        return self._op(other, 0)

    def __or__(self, other):
        return self._op(other, 1)

    def __sub__(self, other):
        return self._op(other, 2)

    def __xor__(self, other):
        return self._op(other, 3)

    def __invert__(self):
        return PlanarNefSet(self._native.transform(0))

    def interior(self):
        """返回相对于二维平面的内部。"""
        return PlanarNefSet(self._native.transform(1))

    def closure(self):
        """返回闭包。"""
        return PlanarNefSet(self._native.transform(2))

    def boundary(self):
        """返回拓扑边界本身，可保留比面更低维的集合。"""
        return PlanarNefSet(self._native.transform(3))
