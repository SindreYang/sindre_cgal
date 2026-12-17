"""带开边界、弧和孤立点的精确球面集合。"""

from fractions import Fraction
from math import gcd
from math import lcm

import numpy as np


def _primitive(row):
    common = gcd(*row)
    if not common:
        raise ValueError("A spherical direction must be nonzero")
    return tuple(x // common for x in row)


def _direction(row):
    row = tuple(row)
    if len(row) != 3:
        raise ValueError("Expected three homogeneous direction coordinates")
    fractions = []
    for value in row:
        if isinstance(value, np.generic):
            value = value.item()
        if isinstance(value, bool) or not isinstance(value, (int, float, Fraction)):
            raise TypeError("Direction coordinates must be integers, floats or Fraction values")
        try:
            fractions.append(Fraction(value))
        except (ValueError, OverflowError) as exc:
            raise ValueError("Direction coordinates must be finite") from exc
    scale = lcm(*(x.denominator for x in fractions))
    values = _primitive(tuple(x.numerator * (scale // x.denominator) for x in fractions))
    if any(x.bit_length() > 4096 for x in values):
        raise ValueError("Exact homogeneous coordinates exceed 4096 bits")
    return tuple(map(str, values))


def _closed(value):
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError("closed must be a boolean")
    return bool(value)


class SphericalNefSet:
    """保留方向正负的精确球面集合，不做浮点归一化。

    输入是方向三元组；接受 float64（解释为精确二进制有理数）、整数、
    Fraction 数组。正比例方向等价，反方向表示对跖点。
    """

    def __init__(self, native):
        self._native = native

    @classmethod
    def empty(cls):
        """构造空的球面集合。"""
        from ._spherical_nef import SphericalNef

        return cls(SphericalNef.content(False))

    @classmethod
    def sphere(cls):
        """构造完整球面，不包括三维内部。"""
        from ._spherical_nef import SphericalNef

        return cls(SphericalNef.content(True))

    @classmethod
    def from_hemisphere(cls, normal, *, closed=True):
        """构造法向量点积为正的一侧；closed=True 包含分界大圆。"""
        from ._spherical_nef import SphericalNef

        return cls(SphericalNef.hemisphere(_direction(normal), _closed(closed)))

    @classmethod
    def from_point(cls, direction):
        """直接构造只包含一个方向的球面集合。"""
        from ._spherical_nef import SphericalNef

        return cls(SphericalNef.isolated(_direction(direction)))

    @classmethod
    def from_arcs(cls, arcs, *, normals=None, closed=True):
        """叠置球面弧，仅选择弧集合，不选择球面区域。

        arcs 为 (N,2,3)，默认用短弧。指定 (N,3) normals 时，沿各
        有向大圆从起点行进到终点，可表达长弧和半圆。开放时不选弧端
        点，但与其他弧内部重合的端点仍属于其他弧。
        """
        from ._spherical_nef import SphericalNef

        edges = []
        for arc in arcs:
            ends = tuple(arc)
            if len(ends) != 2:
                raise ValueError("Each spherical arc requires two endpoints")
            edges.append(tuple(map(_direction, ends)))
        directions = [] if normals is None else list(map(_direction, normals))
        if normals is not None and len(directions) != len(edges):
            raise ValueError("Expected one oriented normal per arc")
        return cls(SphericalNef.arrangement(edges, directions, _closed(closed), False))

    @classmethod
    def from_polygon(cls, vertices, *, normals=None, closed=True):
        """构造沿简单有向大圆弧环行进时左侧的区域。

        允许凹轮廓及跨半球，方向反转选择另一侧。默认短弧；复杂长弧
        可为每条边指定有向圆法线。约束和法线均用精确坐标检查。
        """
        from ._spherical_nef import SphericalNef

        ring = list(map(_direction, vertices))
        if len(ring) > 1 and ring[0] == ring[-1]:
            ring.pop()
        edges = list(zip(ring, ring[1:] + ring[:1]))
        directions = [] if normals is None else list(map(_direction, normals))
        if normals is not None and len(directions) != len(edges):
            raise ValueError("Expected one oriented normal per contour edge")
        return cls(SphericalNef.arrangement(edges, directions, _closed(closed), True))

    def _operation(self, other, mode):
        if not isinstance(other, SphericalNefSet):
            return NotImplemented
        return SphericalNefSet(self._native.operation(other._native, mode))

    def _relation(self, other, mode):
        if not isinstance(other, SphericalNefSet):
            return NotImplemented
        return self._native.relation(other._native, mode)

    def __and__(self, other):
        return self._operation(other, 0)

    def __or__(self, other):
        return self._operation(other, 1)

    def __sub__(self, other):
        return self._operation(other, 2)

    def __xor__(self, other):
        return self._operation(other, 3)

    def __invert__(self):
        return SphericalNefSet(self._native.transform(0))

    def __eq__(self, other):
        return self._relation(other, 0)

    def __le__(self, other):
        return self._relation(other, 1)

    def __lt__(self, other):
        return self._relation(other, 2)

    def __ge__(self, other):
        if not isinstance(other, SphericalNefSet):
            return NotImplemented
        return other._relation(self, 1)

    def __gt__(self, other):
        if not isinstance(other, SphericalNefSet):
            return NotImplemented
        return other._relation(self, 2)

    def interior(self):
        """返回球面的相对内部。"""
        return SphericalNefSet(self._native.transform(1))

    def closure(self):
        """返回球面闭包。"""
        return SphericalNefSet(self._native.transform(2))

    def boundary(self):
        """返回独立的拓扑边界集合，保留真实半环、边和点。"""
        return SphericalNefSet(self._native.transform(3))

    def regularization(self):
        """返回内部的闭包；不修改原集合。"""
        return SphericalNefSet(self._native.transform(4))

    def is_empty(self):
        """判断球面集合是否为空，孤立点不算空。"""
        return self._native.is_empty()

    def is_sphere(self):
        """仅全集为 True，即使只少一个球面点也是 False。"""
        return self._native.is_sphere()

    def contains(self, directions):
        """按集合成员资格（而非闭包）返回一维布尔数组。"""
        return np.asarray(self._native.contains(list(map(_direction, directions))), dtype=bool)

    def get_location(self, direction):
        """返回 (球面单元类型, 在球图内的编号, 是否选中)。"""
        return self._native.locate(_direction(direction))

    def get_sphere_map(self):
        """返回球图快照；有向法线和顶点均为精确原始齐次整数。"""
        result = self._native.sphere_map()
        for v in result["vertices"]:
            v["direction"] = _primitive(tuple(map(int, v["direction"])))
        for h in result["halfedges"] + result["halfloops"]:
            h["normal"] = _primitive(tuple(map(int, h["normal"])))
        return result
