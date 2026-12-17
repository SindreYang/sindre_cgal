"""二维原生线性正则集合与解析圆弧布尔。"""

import numpy as np

_OPERATIONS = {"union": 0, "intersection": 1, "difference": 2, "xor": 3}
_AGGREGATES = {"union": 0, "intersection": 1, "xor": 2}


def _rings(values):
    return [np.asarray(ring, dtype=np.float64, order="C") for ring in values]


def _operation(method, allowed):
    if not isinstance(method, str) or method not in allowed:
        raise ValueError(f"Expected one of {tuple(allowed)}")
    return allowed[method]


class PlanarPolygonSet:
    """可持久修改的原生二维正则线性集合，可计算和表示无界补集。

    sources 形如 [[外环, 孔, ...], ...]。构造时 aggregate 在原生范围中
    求并、相交或异或。空范围的并/异或为空集，交为全平面。
    """

    def __init__(self, sources=(), *, aggregate="union"):
        from sindre_cgal import _planar_set_modes_2

        self._state = _planar_set_modes_2.PlanarPolygonSet(
            [_rings(part) for part in sources], _operation(aggregate, _AGGREGATES),
        )

    def apply(self, other, *, operation):
        """就地更新本集合；other 不变。"""
        self._state.apply(other._state, _operation(operation, _OPERATIONS))

    def insert_disjoint(self, polygon):
        """直接插入确定无交的多边形；接触边界或内部重叠均拒绝。"""
        self._state.insert_disjoint(_rings(polygon))

    def complement(self):
        """就地计算原生正则补集，保留无界分量。"""
        self._state.complement()

    def clear(self):
        """重置为空集。"""
        self._state.clear()

    def get_relation(self, other):
        """集合内部有交/仅接触/分离分别返回 +1/0/-1。"""
        return self._state.get_relation(other._state)

    def get_point_relations(self, points):
        """按每点返回 +1 内部、0 边界、-1 外部。"""
        return self._state.get_point_relations(np.asarray(points, dtype=np.float64, order="C"))

    def locate(self, point):
        """返回包含点的原生分量 [外环, 孔, ...]，不存在则返回 None。

        原生在共同顶点择一；无界分量的外环以 None 标记，可通过孔确定形状。
        """
        coord = np.asarray(point, dtype=np.float64, order="C")
        if coord.shape != (2,):
            raise ValueError("Expected one XY query point")
        return self._state.locate(coord.reshape(1, 2))

    def get_components(self):
        """返回独立分量快照 [[外环, 孔, ...], ...]，无界分量外环为 None。"""
        return self._state.get_components()


def connect_polygon_holes(polygon):
    """用原生零宽连接线把孔环并入一条边界游走；不填孔，可重复顶点。"""
    from sindre_cgal import _planar_set_modes_2

    return _planar_set_modes_2.connect_holes(_rings(polygon))


def circular_polygon_boolean(left, right, *, operation):
    """对解析圆弧和线段围成的有界多区域做二维正则布尔。

    每个操作数为 [[外环, 孔, ...], ...]。每个环由有序 (N,6) 表
    (起点 x/y、弧中点 x/y、终点 x/y) 表示；中间两列都为 NaN 表示直线。
    输出用 RoundedOffsetLoop 表示精确运算后的曲边，不做折线近似；
    展示坐标为 float64，不能作为原精确圆弧输入自动回流。
    """
    from sindre_cgal import _circular_polygon_boolean_2
    from sindre_cgal.rounded_offsets_2 import RoundedOffsetLoop

    data = _circular_polygon_boolean_2.boolean(
        [_rings(part) for part in left], [_rings(part) for part in right], _operation(operation, _OPERATIONS),
    )
    return [[RoundedOffsetLoop(*loop) for loop in part] for part in data]
