"""CGAL 原生有状态周期剖分；整数偏移的单位为周期边长。"""

import numpy as np

_MODES = {"unique": 0, "stored": 1, "unique_cover_domain": 2, "stored_cover_domain": 3}


def _matrix(values, dimension):
    result = np.asarray(values, dtype=np.float64, order="C")
    if result.ndim != 2 or result.shape[1] != dimension:
        raise ValueError(f"Expected (N,{dimension}) periodic coordinates")
    return result


def _point(value, dimension):
    values = np.asarray(value, dtype=np.float64)
    if values.shape != (dimension,):
        raise ValueError(f"Expected one {dimension}D periodic coordinate")
    return values.reshape(1, dimension)


def _integer(value, *, name, minimum=0):
    if (not isinstance(value, (int, np.integer)) or isinstance(value, (bool, np.bool_))
            or not minimum <= value <= np.iinfo(np.int32).max):
        raise ValueError(f"{name} must be an int32 integer >= {minimum}")
    return int(value)


def _offset(value, dimension):
    row = np.asarray(value)
    i32 = np.iinfo(np.int32)
    if (row.shape != (dimension,) or row.dtype.kind not in "iu"
            or row.min() < i32.min or row.max() > i32.max):
        raise ValueError("Expected a signed int32-compatible periodic offset per axis")
    return np.asarray(row, dtype=np.int32, order="C").reshape(1, dimension)


def _mode(value):
    if not isinstance(value, str) or value not in _MODES:
        raise ValueError(f"Expected periodic enumeration mode in {tuple(_MODES)}")
    return _MODES[value]


def _unpack(simplices, dimension):
    ids, offsets = simplices
    return ids, offsets.reshape(len(ids), ids.shape[1], dimension)


class PeriodicDelaunay2:
    """在半开正方形域维护二维 Delaunay；稳定编号从输入行号开始。

    不自动回绕点或接受重合点。删除不重排编号，原生覆盖可在编辑后改变。
    结果快照独立于对象；单纯形行号在编辑或转换覆盖后不再有效。
    """

    def __init__(self, points, *, period=1.0, origin=None):
        from sindre_cgal import _periodic_triangulation_2

        center = _point(np.zeros(2) if origin is None else origin, 2)
        self._state = _periodic_triangulation_2.PeriodicDelaunay2(_matrix(points, 2), center, float(period))

    def insert(self, point):
        """插入一个周期点并返回新编号。"""
        return self._state.insert(_point(point, 2))

    def remove(self, point_id):
        """删除一个编号；拒绝未知或已经删除的编号。"""
        self._state.remove(_integer(point_id, name="point_id"))

    def move(self, point_id, point):
        """移动一个点并保留编号，目标不得被其他点占用。"""
        self._state.move(_integer(point_id, name="point_id"), _point(point, 2))

    def get_cover(self):
        """返回 (当前覆盖张数, 可否用一张表示)。"""
        return self._state.get_cover()

    def set_cover(self, sheets):
        """转换为一张或九张覆盖；空对象和不安全的一张转换均拒绝。"""
        self._state.set_cover(_integer(sheets, name="sheets"))

    def get_simplices(self, dimension=2, *, mode="unique"):
        """返回 (编号, 每个角的整数偏移)；维度 0/1/2 为点/边/面。

        四种原生枚举为 unique、stored、unique_cover_domain、stored_cover_domain。
        实际展开坐标为原始坐标加整数偏移乘周期。
        """
        return _unpack(self._state.get_simplices(_integer(dimension, name="dimension"), _mode(mode)), 2)

    def locate(self, point):
        """返回 (类别, 局部编号, 所在面的编号与偏移)；边编号为对面的角号。"""
        kind, local, ids, off = self._state.locate(_point(point, 2))
        return ("vertex", "edge", "face", "empty")[kind], local, _unpack((ids, off), 2)

    def get_nearest_vertex(self, point):
        """精确比较最短周期距离，等距选最小编号，空集合返回 None。

        使用原生精确数扫描当前站点，避免周期剖分在接缝位置漏掉副本。
        """
        result = self._state.nearest(_point(point, 2))
        return None if result < 0 else result

    def get_circumcircle_side(self, face, point, *, offset=(0, 0), mode="unique"):
        """在所选面的副本对查询点的指定副本做精确有向圆谓词（-1/0/+1）。"""
        return self._state.circle_side(_point(point, 2), _integer(face, name="face"), _mode(mode), _offset(offset, 2))

    def get_face_side(self, face, point, *, offset=(0, 0), mode="unique"):
        """查询点的指定副本位于所选面外/边界/内时分别返回 -1/0/+1。"""
        return self._state.face_side(_point(point, 2), _integer(face, name="face"), _mode(mode), _offset(offset, 2))

    def get_conflicts(self, point):
        """返回原生冲突面和边界边；已存在的点返回两个空表。"""
        return tuple(_unpack(part, 2) for part in self._state.conflicts(_point(point, 2)))

    def get_dual_points(self, *, stored=False):
        """按面枚举返回原生 Voronoi 点，使用实际坐标，不强制回绕。"""
        return self._state.get_dual_points(stored)

    def get_dual_segments(self, *, stored=False):
        """按边枚举返回原生 Voronoi 线段 (N,2,2)，保留两圆心的原生周期匹配。"""
        return self._state.get_dual_segments(stored).reshape(-1, 2, 2)


class _Periodic3:
    def _init(self, native, points, weights, period, origin):
        center = _point(np.zeros(3) if origin is None else origin, 3)
        xyz = _matrix(points, 3)
        power = np.asarray(weights, dtype=np.float64, order="C")
        if power.shape != (len(xyz),):
            raise ValueError("Expected one weight per (N,3) periodic point")
        self._state = native(xyz, power.reshape(-1, 1), center, float(period))

    def remove(self, point_id):
        """删除可见点而不重排其他编号；隐藏点暂不支持直接删除。"""
        self._state.remove(_integer(point_id, name="point_id"))

    def move(self, point_id, point):
        """移动可见点并保留编号和权重，拒绝重合目标和隐藏点。"""
        self._state.move(_integer(point_id, name="point_id"), _point(point, 3))

    def get_cover(self):
        """返回 (当前覆盖张数, 是否可安全转换为一张)。"""
        return self._state.get_cover()

    def set_cover(self, sheets):
        """转换至 1 或 27 张覆盖；空剖分和不安全转换均拒绝。"""
        self._state.set_cover(_integer(sheets, name="sheets"))

    def is_valid(self):
        """执行 CGAL 原生拓扑和空球或功率球检查。"""
        return self._state.is_valid()

    def get_simplices(self, dimension=3, *, mode="unique"):
        """原生点/边/面/单元枚举，返回 (稳定编号, 整数周期偏移)。"""
        return _unpack(self._state.get_simplices(_integer(dimension, name="dimension"), _mode(mode)), 3)

    def locate(self, point):
        """返回 (类别, 局部角 A/B, 查询周期偏移, 所在单元编号与偏移)。

        把查询点和单元各角分别加上其整数偏移乘边长，可在同一展开空间比较。
        局部编号在顶点/边分别指端点，面指被排除的四面体角。
        """
        kind, first, second, shift, ids, off = self._state.locate(_point(point, 3))
        return ("vertex", "edge", "facet", "cell", "empty")[kind], (first, second), shift[0], _unpack((ids, off), 3)

    def _nearest(self, point):
        result = self._state.nearest(_point(point, 3))
        return None if result < 0 else result

    def _side(self, cell, point, weight, offset, mode):
        return self._state.sphere_side(
            _point(point, 3), float(weight), _integer(cell, name="cell"), _mode(mode), _offset(offset, 3)
        )

    def _periodic_side(self, cell, point, weight, stored):
        return self._state.periodic_sphere_side(_point(point, 3), float(weight), _integer(cell, name="cell"), stored)

    def get_dual_points(self, *, mode="unique"):
        """按单元枚举返回对应副本的 Voronoi 中心或功率中心 (N,3)。"""
        return self._state.get_dual_points(_mode(mode))

    def get_dual_segments(self, *, stored=False):
        """按面枚举返回 CGAL 匹配周期偏移的对偶线段 (N,2,3)。"""
        return self._state.get_dual_segments(stored).reshape(-1, 2, 3)

    def get_dual_polygons(self, *, stored=False):
        """按边枚举返回对偶多边形 (CSR 偏移, 原生环序顶点)。"""
        return self._state.get_dual_lower(1, stored)

    def get_dual_cells(self, *, stored=False):
        """按顶点枚举返回对偶多面体 (CSR 偏移, 原生顶点)，不附加面索引。"""
        return self._state.get_dual_lower(0, stored)


class PeriodicDelaunay3(_Periodic3):
    """在半开立方周期域维护三维原生 Delaunay，不自动回绕或合并重合点。"""

    def __init__(self, points, *, period=1.0, origin=None):
        from sindre_cgal import _periodic_triangulation_3

        coords = _matrix(points, 3)
        self._init(_periodic_triangulation_3.PeriodicDelaunay3, coords, np.zeros(len(coords)), period, origin)

    def insert(self, point):
        """插入一个点并返回未使用过的编号。"""
        return self._state.insert(_point(point, 3), 0.0)

    def get_nearest_vertex(self, point):
        """返回周期最近普通顶点编号，空剖分返回 None。"""
        return self._nearest(point)

    def get_sphere_side(self, cell, point, *, offset=(0, 0, 0), mode="unique"):
        """精确查询指定副本在所选单元外接球外/上/内，分别返回 -1/0/+1。"""
        return self._side(cell, point, 0.0, offset, mode)

    def get_periodic_sphere_side(self, cell, point, *, stored=False):
        """调用原生周期外接球查询，以原生规则检查多个查询副本。"""
        return self._periodic_side(cell, point, 0.0, stored)


class PeriodicRegular3(_Periodic3):
    """在半开立方域维护加权正则周期剖分，权重为平方距离单位。

    权重与旧的一次性正则剖分同样要求 0 <= weight < period**2/64。
    此状态接口不接受重合裸坐标；维护真实隐藏站点及稳定编号。
    """

    def __init__(self, points, weights, *, period=1.0, origin=None):
        from sindre_cgal import _periodic_weighted_triangulation_3

        self._init(_periodic_weighted_triangulation_3.PeriodicRegular3, points, weights, period, origin)

    def insert(self, point, weight):
        """插入加权站点并返回稳定编号，站点可能真实隐藏。"""
        return self._state.insert(_point(point, 3), float(weight))

    def get_hidden_ids(self):
        """返回当前被原生正则剖分隐藏的站点编号，可随编辑重新显现。"""
        return self._state.get_hidden_ids()

    def get_nearest_power_vertex(self, point):
        """返回指定周期点的功率最近可见顶点，空剖分返回 None。"""
        return self._nearest(point)

    def get_power_sphere_side(self, cell, point, *, weight=0.0, offset=(0, 0, 0), mode="unique"):
        """精确查询指定加权副本在所选单元的功率球外/上/内（-1/0/+1）。"""
        return self._side(cell, point, weight, offset, mode)

    def get_periodic_power_sphere_side(self, cell, point, *, weight=0.0, stored=False):
        """调用 CGAL 原生周期功率球查询，以原生规则检查多个查询副本。"""
        return self._periodic_side(cell, point, weight, stored)
