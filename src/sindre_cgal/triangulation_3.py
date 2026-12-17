"""原生三维基础剖分、快速定位、Delaunay 及正则剖分的状态式接口。"""

import operator

import numpy as np


def _coordinates(value, *, single=False):
    p = np.asarray(value)
    if (p.shape != (3,) if single else p.ndim != 2 or p.shape[1] != 3) or p.dtype.kind not in "fiu":
        raise ValueError("Expected real XYZ coordinates")
    return np.asarray(p, dtype=np.float64, order="C")


def _one_id(value):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError("Expected a nonnegative int32 vertex ID")
    i = operator.index(value)
    if not 0 <= i < np.iinfo(np.int32).max:
        raise ValueError("Expected a nonnegative int32 vertex ID")
    return i


def _ids(values, size):
    ids = np.asarray(values)
    if (ids.shape != (size,) or ids.dtype.kind not in "iu"
            or ids.min() < 0 or ids.max() >= np.iinfo(np.int32).max):
        raise ValueError("Expected nonnegative int32 vertex IDs")
    return np.asarray(ids, dtype=np.int32, order="C")


class _Triangulation3:
    """所有索引都引用创建后不重用的原始站点号，状态不支持并行修改。"""

    def get_dimension(self):
        """返回仿射维数；空剖分为 -1。"""
        return self._native.get_dimension()

    def get_finite_cells(self):
        """返回有限四面体索引；不足三维时为空的 (0,4) 数组。"""
        return self._native.get_finite_cells()


class BaseTriangulation3(_Triangulation3):
    """基础几何剖分，支持不保持 Delaunay 性质的原生局部修改。"""

    def __init__(self, points):
        from ._tri3_base import BaseTriangulation3 as Native

        self._native = Native(_coordinates(points))

    def get_location(self, point):
        """定位单纯形；结果的 kind、vertex_ids 可查看，可用于一次原生已定位插入。"""
        return self._native.get_location(_coordinates(point, single=True))

    def insert(self, point):
        """插入一点并返回编号；点已存在时返回原编号。"""
        return self._native.insert(_coordinates(point, single=True))

    def insert_located(self, location):
        """复用同一剖分未更改状态的原生定位，避免再次定位；过期定位报错。"""
        return self._native.insert_located(location)

    def insert_outside(self, point):
        """直接调用外侧插入：点必须在当前凸包或仿射包之外。"""
        return self._native.insert_outside(_coordinates(point, single=True))

    def flip_edge(self, first, second):
        """尝试围绕有限边执行 3→2 原生翻转，几何不能翻转时返回 False。"""
        return self._native.flip_edge(_one_id(first), _one_id(second))

    def flip_facet(self, vertex_ids):
        """尝试围绕有限面执行 2→3 原生翻转，几何不能翻转时返回 False。"""
        return self._native.flip_facet(_ids(vertex_ids, 3))

    def get_segment_cells(self, start, stop):
        """返回按线段方向访问的四面体编号；无限顶点用 -1 表示。"""
        return self._native.get_segment_cells(_coordinates(start, single=True), _coordinates(stop, single=True))

    def get_segment_simplices(self, start, stop):
        """返回原生混合维度遍历，每行先是维度再是至多 4 个顶点号。

        有效列数由维数决定；非有效列和无限顶点都用 -1。
        """
        return self._native.get_segment_simplices(_coordinates(start, single=True), _coordinates(stop, single=True))


class FastTriangulation3(_Triangulation3):
    """只读的 CGAL Fast_location 层次剖分，可复用以加速反复三维查询。"""

    def __init__(self, points):
        from ._tri3_base import FastTriangulation3 as Native

        self._native = Native(_coordinates(points))

    def get_location(self, point):
        """通过层次结构返回 (类别, 顶点号)，两类外侧均为空顶点数组。"""
        return self._native.get_location(_coordinates(point, single=True))


class DelaunayTriangulation3(_Triangulation3):
    """可更新的原生三维 Delaunay 剖分，内部几何精确，有限对偶输出为 float64。"""

    def __init__(self, points):
        from ._tri3_delaunay import DelaunayTriangulation3 as Native

        self._native = Native(_coordinates(points))

    def insert(self, point):
        """插入一点，重复坐标返回原编号。"""
        return self._native.insert(_coordinates(point, single=True))

    def remove(self, vertex_id):
        """删除一个有限站点；编号不会在下一次插入时被重用。"""
        self._native.remove(_one_id(vertex_id))

    def move(self, vertex_id, point):
        """移动一个有限站点并保留 ID，拒绝与其他站点重合。"""
        self._native.move(_one_id(vertex_id), _coordinates(point, single=True))

    def get_nearest_vertex(self, point):
        """返回欧氏最近站点的 ID；空剖分返回 None，并列不保证固定顺序。"""
        return self._native.get_nearest_vertex(_coordinates(point, single=True))

    def get_circumsphere_side(self, cell, point):
        """判断查询点在所给有限四面体外接球的内 (+1)、边界 (0) 或外 (-1)。"""
        return self._native.get_circumsphere_side(_ids(cell, 4), _coordinates(point, single=True))

    def get_circumcircle_side(self, facet, point):
        """判断共面查询点相对给定有限面的外接圆的位置，返回 +1、0 或 -1。"""
        return self._native.get_circumcircle_side(_ids(facet, 3), _coordinates(point, single=True))

    def get_conflicts(self, point):
        """返回 (冲突胞元, 腔边界面, 腔内面)，不插入查询点。

        支持 2D/3D；2D 低维行剩余列填 -1，无穷远顶点也用 -1。
        """
        return self._native.get_conflicts(_coordinates(point, single=True))

    def get_dual_cell(self, cell):
        """返回指定有限四面体的 Voronoi 顶点。"""
        return self._native.get_dual_cell(_ids(cell, 4))

    def get_dual_facet(self, facet):
        """返回 (类别, 坐标)：point 为一点，segment 为两端，ray 为起点和方向。"""
        return self._native.get_dual_facet(_ids(facet, 3))


def _weights(values, size=None):
    w = np.asarray(values)
    if w.shape != (() if size is None else (size,)) or w.dtype.kind not in "fiu":
        raise ValueError("Expected real power weight(s)")
    return float(w) if size is None else np.asarray(w, dtype=np.float64, order="C")


class RegularTriangulation3(_Triangulation3):
    """可复用的带权正则剖分，权重单位为坐标单位的平方。

    隐藏点保留原编号；相同坐标不同权重是不同站点。当前仅能直接删除
    可见站点，可见站点删除后，CGAL 会恢复其隐藏的站点。对偶坐标以 float64 输出。
    """

    def __init__(self, points, weights):
        from ._tri3_regular import RegularTriangulation3 as Native

        p = _coordinates(points)
        self._native = Native(p, _weights(weights, len(p)))

    def get_hidden_vertices(self):
        """返回当前隐藏的源站点 ID，不重排或丢弃这些站点。"""
        return self._native.get_hidden_vertices()

    def insert(self, point, weight):
        """插入一个带权站点；无论可见或隐藏均返回固定 ID。"""
        return self._native.insert(_coordinates(point, single=True), _weights(weight))

    def remove(self, vertex_id):
        """删除指定可见站点，之后 CGAL 自行重插受其遮蔽的站点。"""
        self._native.remove(_one_id(vertex_id))

    def get_nearest_power_vertex(self, point):
        """返回幂距离最小的可见 ID；空剖分返回 None。"""
        return self._native.get_nearest_power_vertex(_coordinates(point, single=True))

    def get_power_sphere_side(self, cell, point, weight=0):
        """判定带权点相对有限四面体幂球的内 (+1)、边界 (0) 或外 (-1)。"""
        return self._native.get_power_sphere_side(_ids(cell, 4), _coordinates(point, single=True), _weights(weight))

    def get_power_circle_side(self, facet, point, weight=0):
        """判定共面带权点的圆侧，返回 +1、0 或 -1。"""
        return self._native.get_power_circle_side(_ids(facet, 3), _coordinates(point, single=True), _weights(weight))

    def get_power_segment_side(self, first, second, point, weight=0):
        """在一维剖分上判定与当前有限边共线的带权点的幂侧。"""
        return self._native.get_power_segment_side(
            _one_id(first), _one_id(second), _coordinates(point, single=True), _weights(weight),
        )

    def get_conflicts(self, point, weight=0):
        """返回 (冲突胞元, 腔边界面, 腔内面)，不插入；隐藏查询可返回空腔。"""
        return self._native.get_conflicts(_coordinates(point, single=True), _weights(weight))

    def get_dual_cell(self, cell):
        """返回指定有限四面体的 Laguerre 对偶点。"""
        return self._native.get_dual_cell(_ids(cell, 4))

    def get_dual_facet(self, facet):
        """返回 (类别, 坐标)，与 Delaunay 面对偶采用同一结果约定。"""
        return self._native.get_dual_facet(_ids(facet, 3))
