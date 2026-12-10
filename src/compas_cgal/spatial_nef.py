"""保留开闭边界、低维分划和无界区域的精确三维 Nef 集合。"""
import numpy as np


class SpatialNefSet:
    """原生三维 Nef 集合。按输入 float64 的精确二进制有理值计算。

    &、|、-、^、~ 分别为交、并、差、对称差和补；不隐式正则化，
    可保留纯面、边、点或无界区域。不是三角网格布尔接口。
    """

    def __init__(self, native):
        self._native=native

    @classmethod
    def empty(cls):
        """构造空集。"""
        from compas_cgal._spatial_nef import SpatialNef
        return cls(SpatialNef.space(False))

    @classmethod
    def complete(cls):
        """构造全集。"""
        from compas_cgal._spatial_nef import SpatialNef
        return cls(SpatialNef.space(True))

    @classmethod
    def from_halfspace(cls, coefficients, *, closed=True):
        """构造 a*x+b*y+c*z+d >= 0（或 > 0）的无界半空间。"""
        from compas_cgal._spatial_nef import SpatialNef
        c=np.asarray(coefficients,dtype=np.float64)
        if c.shape!=(4,):
            raise ValueError("Expected halfspace coefficients (a,b,c,d)")
        if not isinstance(closed,(bool,np.bool_)):
            raise TypeError("closed must be a boolean")
        return cls(SpatialNef.halfspace(*c,bool(closed)))

    def locate(self, points):
        """返回 (included, dimension)，逐行标记成员及所在 SNC 分划的 0–3 维。"""
        v=np.asarray(points,dtype=np.float64,order="C")
        if v.ndim!=2 or v.shape[1]!=3:
            raise ValueError("Expected (N,3) Nef query points")
        marks,dimension=self._native.locate(v)
        return marks.astype(bool,copy=False),dimension

    def contains(self, points):
        """按实际集合（而非闭包）判断，返回逐点布尔值。"""
        return self.locate(points)[0]

    def _operation(self, other, mode):
        if not isinstance(other,SpatialNefSet):
            return NotImplemented
        return SpatialNefSet(self._native.operation(other._native,mode))

    def __and__(self, other):
        return self._operation(other,0)

    def __or__(self, other):
        return self._operation(other,1)

    def __sub__(self, other):
        return self._operation(other,2)

    def __xor__(self, other):
        return self._operation(other,3)

    def __invert__(self):
        return SpatialNefSet(self._native.transform(0))

    def interior(self):
        """返回相对于三维环境的内部。"""
        return SpatialNefSet(self._native.transform(1))

    def closure(self):
        """返回集合的闭包。"""
        return SpatialNefSet(self._native.transform(2))

    def boundary(self):
        """返回集合的拓扑边界。"""
        return SpatialNefSet(self._native.transform(3))

    def regularization(self):
        """返回内部的闭包；明确移除独立低维片。"""
        return SpatialNefSet(self._native.transform(4))
