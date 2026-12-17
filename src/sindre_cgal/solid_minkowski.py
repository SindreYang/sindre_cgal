"""有界标准核 Nef_3 与三维 Minkowski 和。"""

import numpy as np

from ._mesh_query import _query_mesh_arrays
from ._nef_arrays import clip_args
from ._nef_arrays import mesh_arrays
from ._nef_arrays import points3


def get_minkowski_sum(left, right):
    """接受两个一致朝外的闭合三角壳，返回和体的顶点/三角面数组。

    和体是 a+b 的点集，不是并集。每个输入必须是单个连通流形壳，
    非凸输入可用。内部使用精确 Nef 运算；输出 float64 后再次检查。
    如果和体含多个不连通的边界壳（如封闭内腔），或不能无退化地
    转为 float64 单壳，则报错，不静默删除壳面。复杂体的时间可很高。
    """
    from ._minkowski_sum_3 import add

    return add(*_query_mesh_arrays(left), *_query_mesh_arrays(right))


class NefSet:
    """用于有界集合与 Minkowski 的标准精确核；不能与 SpatialNefSet 混算。

    内部保留点、边、面、实心分量与开闭标记；需要无界输入请使用扩展核。
    """

    def __init__(self, native):
        self._native = native

    @classmethod
    def empty(cls):
        """返回有界核的空集。"""
        from ._minkowski_sum_3 import BoundedNef

        return cls(BoundedNef.empty())

    @classmethod
    def from_mesh(cls, mesh, *, open_surface=False):
        """从三角网格建立闭体或显式开放曲面；嵌套闭壳按奇偶建立空腔。"""
        from ._minkowski_sum_3 import BoundedNef

        if not isinstance(open_surface, (bool, np.bool_)):
            raise TypeError("open_surface must be boolean")
        return cls(BoundedNef.from_mesh(*_query_mesh_arrays(mesh), bool(open_surface)))

    @classmethod
    def from_points(cls, points):
        """构造一个或多个精确有限点。"""
        from ._minkowski_sum_3 import BoundedNef

        return cls(BoundedNef.from_points(points3(points, empty=True)))

    @classmethod
    def from_segment(cls, first, last):
        """构造由两个不同点界定的闭线段。"""
        from ._minkowski_sum_3 import BoundedNef

        return cls(BoundedNef.from_segment(points3([first, last])))

    @classmethod
    def from_facet(cls, points):
        """构造非退化、无孔、共面的凸单面集合。"""
        from ._minkowski_sum_3 import BoundedNef

        return cls(BoundedNef.from_facet(points3(points)))

    def is_empty(self):
        return self._native.is_empty()

    def is_simple(self):
        return self._native.is_simple()

    def is_valid(self):
        return self._native.is_valid()

    def has_volume(self):
        return self._native.has_volume()

    def locate(self, points):
        """返回逐点 (实际是否选中, SNC 维度 0–3)。"""
        marks, dims = self._native.locate(points3(points, empty=True))
        return marks.astype(bool, copy=False), dims

    def contains(self, points):
        return self.locate(points)[0]

    def clip_plane(self, coefficients, *, selection="closed"):
        """使用原生单独平面算法裁剪正侧；也可只交于平面或保留严格正侧。"""
        return NefSet(self._native.clip(*clip_args(coefficients, selection)))

    def to_polygon_mesh(self, *, triangulate=True):
        """导出精确集合的多壳边界几何；输出不编码开闭标记。"""
        if not isinstance(triangulate, (bool, np.bool_)):
            raise TypeError("triangulate must be boolean")
        return mesh_arrays(self._native.to_mesh(bool(triangulate)), triangulate)

    def interior(self):
        """取得三维内部；普通体的结果不含外壳。"""
        return NefSet(self._native.transform(0))

    def closure(self):
        return NefSet(self._native.transform(1))

    def boundary(self):
        return NefSet(self._native.transform(2))

    def regularization(self):
        return NefSet(self._native.transform(3))

    def _compare(self, other, mode):
        if not isinstance(other, NefSet):
            return NotImplemented
        return self._native.compare(other._native, mode)

    def __eq__(self, other):
        return self._compare(other, 0)

    def __le__(self, other):
        return self._compare(other, 1)

    def __lt__(self, other):
        return self._compare(other, 2)

    def _set_op(self, other, mode):
        if not isinstance(other, NefSet):
            return NotImplemented
        return NefSet(self._native.set_operation(other._native, mode))

    def __and__(self, other):
        return self._set_op(other, 0)

    def __or__(self, other):
        return self._set_op(other, 1)

    def __sub__(self, other):
        return self._set_op(other, 2)

    def __xor__(self, other):
        return self._set_op(other, 3)

    def minkowski_sum(self, other):
        """返回原生精确和集，不修改输入，也不强制输出单一闭壳或闭包。

        至少一个操作数须有三维体积，且两者非空、有界。开放体和有限低维
        点线面可参与；低维面须凸且无孔，同一平面的体面须使用一致选中标记。
        """
        if not isinstance(other, NefSet):
            raise TypeError("Minkowski requires two bounded NefSet values")
        return NefSet(self._native.minkowski(other._native))
