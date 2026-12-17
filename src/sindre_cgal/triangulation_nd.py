"""CGAL 原生动态维剖分，支持环境维数 2 至 8，不改变旧的一次性接口。"""

from typing import NamedTuple

import numpy as np

from .triangulation_3 import _one_id
from .triangulation_3 import _weights


def _points(values):
    p = np.asarray(values)
    if p.ndim != 2 or not 2 <= p.shape[1] <= 8 or p.dtype.kind not in "iuf":
        raise ValueError("Expected real (N,D) coordinates with dimension 2 to 8")
    return np.asarray(p, dtype=np.float64, order="C")


def _point(value):
    p = np.asarray(value)
    if p.ndim != 1 or p.dtype.kind not in "iuf":
        raise ValueError("Expected a real point with matching ambient dimension")
    return np.asarray(p, dtype=np.float64, order="C")


def _indices(values):
    ids = np.asarray(values)
    if (ids.ndim != 1 or not ids.size or ids.dtype.kind not in "iu"
            or ids.min() < 0 or ids.max() >= np.iinfo(np.int32).max):
        raise ValueError("Expected a nonempty sequence of nonnegative int32 IDs")
    return np.asarray(ids, dtype=np.int32, order="C")


class NDCells(NamedTuple):
    """单元、邻接行号和无限标志；-1 表示无限顶点或没有返回的邻接单元。"""

    simplices: np.ndarray
    neighbors: np.ndarray
    infinite: np.ndarray


class NDLocation(NamedTuple):
    """原生位置类别、精确命中的单纯形顶点及定位所在单元。"""

    kind: str
    simplex: np.ndarray
    cell: np.ndarray


class _State:
    def get_dimension(self):
        """返回实际仿射维数，不足环境维时仍保留原生低维剖分。"""
        return self._native.get_dimension()

    def get_cells(self, *, include_infinite=False):
        """返回单元快照，可显式包括原生无限单元并保留真实邻接。"""
        return NDCells(*self._native.get_cells(bool(include_infinite)))

    def is_valid(self):
        """调用原生拓扑和几何有效性检查。"""
        return self._native.is_valid()

    def get_visible_vertices(self):
        """返回可见的稳定站点编号。"""
        return self._native.get_visible_vertices()


class TriangulationND(_State):
    """普通几何剖分，不保证 Delaunay；可在合法单纯形和合法空腔内原生插入。"""

    def __init__(self, points):
        from ._triangulation_nd_state import TriangulationND as Native

        self._native = Native(_points(points))

    def insert(self, point):
        """添加一点，重复点返回原编号。"""
        return self._native.insert(_point(point))

    def get_containing_cell(self, point):
        """仅使用普通原生定位返回附近单元中的原始顶点号。"""
        return self._native.get_containing_cell(_point(point))

    def get_location(self, point):
        """返回原生精确位置类别及单纯形、单元顶点。"""
        return NDLocation(*self._native.get_location(_point(point)))

    def insert_in_simplex(self, point, vertex_ids):
        """从验证过的有限单纯形相对内部插入一点。"""
        return self._native.insert_in_simplex(_point(point), _indices(vertex_ids))

    def insert_outside(self, point):
        """只使用原生凸包或仿射包外插入操作。"""
        return self._native.insert_outside(_point(point))

    def insert_in_cavity(self, point, cell_rows):
        """按当前有限单元行号选空腔，严格检查星形、连通、原有顶点与边界。"""
        return self._native.insert_in_cavity(_point(point), _indices(cell_rows))


class DelaunayTriangulationND(_State):
    """可更新的动态维欧氏 Delaunay 及真实冲突查询。"""

    def __init__(self, points):
        from ._triangulation_nd_state import DelaunayTriangulationND as Native

        self._native = Native(_points(points))

    def insert(self, point):
        """在当前剖分中原生插入站点。"""
        return self._native.insert(_point(point))

    def remove(self, vertex_id):
        """从当前 Delaunay 剖分中局部删除有限站点，其他号不变。"""
        self._native.remove(_one_id(vertex_id))

    def get_location(self, point):
        """原生定位及单纯形分类。"""
        return NDLocation(*self._native.get_location(_point(point)))

    def get_conflicts(self, point):
        """返回 (原生冲突单元, 腔边界面)，不插入。"""
        return self._native.get_conflicts(_point(point))


class RegularTriangulationND(_State):
    """动态维带权正则剖分，站点权重采用坐标单位的平方。"""

    def __init__(self, points, weights):
        from ._triangulation_nd_state import RegularTriangulationND as Native

        p = _points(points)
        self._native = Native(p, _weights(weights, len(p)))

    def insert(self, point, weight=0):
        """插入一个带权站点，返回稳定编号，包括隐藏候选。"""
        return self._native.insert(_point(point), _weights(weight))

    def insert_if_in_star(self, point, anchor, *, weight=0):
        """调用原生指定星域内才插入的操作；不插入时返回 None。"""
        return self._native.insert_if_in_star(_point(point), _weights(weight), _one_id(anchor))

    def get_location(self, point, *, weight=0):
        """返回原生带权位置类别和索引。"""
        return NDLocation(*self._native.get_location(_point(point), _weights(weight)))

    def get_conflicts(self, point, *, weight=0):
        """查询原生功率冲突区和边界，不插入；被隐藏的候选没有腔。"""
        return self._native.get_conflicts(_point(point), _weights(weight))

    def get_hidden_vertices(self):
        """返回当前不在可见正则剖分里的原始站点编号。"""
        return self._native.get_hidden_vertices()
