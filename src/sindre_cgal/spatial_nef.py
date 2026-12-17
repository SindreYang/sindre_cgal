"""保留开闭边界、低维分划和无界区域的精确三维 Nef 集合。"""
import numpy as np

from sindre_cgal._mesh_query import _query_mesh_arrays
from sindre_cgal._nef_arrays import clip_args
from sindre_cgal._nef_arrays import mesh_arrays
from sindre_cgal._nef_arrays import points3
from sindre_cgal._nef_arrays import polylines3


class NefVertexSphere:
    """Nef 顶点附近的原生球面方向集，持有原集合快照。"""

    def __init__(self, native):
        self._native = native

    def locate(self, directions):
        """按非零方向返回 (是否属于, 球面分划维数 0–2)。不需要归一化方向。"""
        marked, dims = self._native.locate(points3(directions, empty=True))
        return marked.astype(bool, copy=False), dims

    def contains(self, directions):
        """按原生球面方向标记返回逐方向布尔向量。"""
        return self.locate(directions)[0]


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
        from sindre_cgal._spatial_nef import SpatialNef
        return cls(SpatialNef.space(False))

    @classmethod
    def complete(cls):
        """构造全集。"""
        from sindre_cgal._spatial_nef import SpatialNef
        return cls(SpatialNef.space(True))

    @classmethod
    def from_halfspace(cls, coefficients, *, closed=True):
        """构造 a*x+b*y+c*z+d >= 0（或 > 0）的无界半空间。"""
        from sindre_cgal._spatial_nef import SpatialNef
        c=np.asarray(coefficients,dtype=np.float64)
        if c.shape!=(4,):
            raise ValueError("Expected halfspace coefficients (a,b,c,d)")
        if not isinstance(closed,(bool,np.bool_)):
            raise TypeError("closed must be a boolean")
        return cls(SpatialNef.halfspace(*c,bool(closed)))

    @classmethod
    def from_mesh(cls, mesh, *, open_surface=False):
        """从原生三角网格构造有限精确集合。

        默认闭合壳以嵌套奇偶定义闭体（可有空腔或独立壳）；open_surface=True
        时每个组件都须为开放、无自交的定向流形，只保留其曲面。
        """
        from sindre_cgal._spatial_nef import SpatialNef

        if not isinstance(open_surface, (bool, np.bool_)):
            raise TypeError("open_surface must be boolean")
        return cls(SpatialNef.from_mesh(*_query_mesh_arrays(mesh), bool(open_surface)))

    @classmethod
    def from_polygon(cls, vertices):
        """构造闭合边界的有限共面多边形集合，支持凹边界，不添加三维体积。"""
        from sindre_cgal._spatial_nef import SpatialNef

        return cls(SpatialNef.from_polygon(points3(vertices)))

    @classmethod
    def from_points(cls, points):
        """构造有限的精确点集合；允许空集合与重复点。"""
        from sindre_cgal._spatial_nef import SpatialNef

        return cls(SpatialNef.from_points(points3(points, empty=True)))

    @classmethod
    def from_segment(cls, first, last):
        """从两个不同点构造闭线段集合。"""
        from sindre_cgal._spatial_nef import SpatialNef

        return cls(SpatialNef.from_segment(points3([first, last])))

    @classmethod
    def from_polylines(cls, polylines):
        """从边链构造线集合；暂不接收重复点、相交或重叠线段。"""
        from sindre_cgal._spatial_nef import SpatialNef

        return cls(SpatialNef.from_polylines(*polylines3(polylines)))

    def is_valid(self):
        """核查 CGAL SNC 分划的组合结构。"""
        return self._native.is_valid()

    def is_simple(self):
        """判断原生边/顶点是否满足 CGAL 的简单、二流形转换条件。"""
        return self._native.is_simple()

    def is_empty(self):
        return self._native.is_empty()

    def is_space(self):
        return self._native.is_space()

    def __eq__(self, other):
        if not isinstance(other, SpatialNefSet):
            return NotImplemented
        return self._native.equals(other._native)

    def __le__(self, other):
        if not isinstance(other, SpatialNefSet):
            return NotImplemented
        return self._native.is_subset(other._native)

    def __lt__(self, other):
        if not isinstance(other, SpatialNefSet):
            return NotImplemented
        return self._native.is_proper_subset(other._native)

    def clip_plane(self, coefficients, *, selection="closed"):
        """保留平面正侧、严格正侧或仅平面，选择 closed / open / plane。

        扩展核通过精确原生半空间集合完成；标准有界核 NefSet 另有直接裁剪。
        """
        return SpatialNefSet(self._native.clip(*clip_args(coefficients, selection)))

    def affine(self, matrix):
        """按 (3,4) 仿射矩阵计算精确像，不修改自己；拒绝奇异矩阵。"""
        return SpatialNefSet(self._native.affine(np.asarray(matrix, dtype=np.float64, order="C")))

    def get_vertex_sphere_map(self, vertex):
        """返回确切 SNC 顶点的局部球面方向集，不把几何面或边内部当顶点。"""
        p = points3([vertex])[0]
        return NefVertexSphere(self._native.sphere_map(*p))

    def to_mesh(self):
        """输出一个封闭、简单、有限壳的多边形数组；开放选择先显式闭包。"""
        return self._native.to_mesh(False, False)

    def to_polygon_mesh(self, *, triangulate=False):
        """导出可表达成网格的有界面，保留多个面壳并按需三角化。

        无界值、独立点/线或不能形成有效网格会拒绝。输出是几何载体，
        不编码原 Nef 的开闭标记；float64 舍入后重新检查网格。
        """
        if not isinstance(triangulate, (bool, np.bool_)):
            raise TypeError("triangulate must be boolean")
        return mesh_arrays(self._native.to_mesh(bool(triangulate), True), triangulate)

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
