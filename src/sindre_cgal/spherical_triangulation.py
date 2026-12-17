"""可编辑的本征球面 Delaunay。一次性径向投影接口保持不变。"""

from typing import NamedTuple

import numpy as np

from .triangulation_3 import _coordinates
from .triangulation_3 import _ids
from .triangulation_3 import _one_id


class SphericalTopology(NamedTuple):
    """球面面、邻接、幽灵面及边类型的独立快照。"""

    faces: np.ndarray
    neighbors: np.ndarray
    ghost_faces: np.ndarray
    edges: np.ndarray
    edge_types: np.ndarray


class SphericalArc(NamedTuple):
    """CGAL 球面圆弧：起终点、圆心、支撑平面法向及半径。"""

    endpoints: np.ndarray
    center: np.ndarray
    normal: np.ndarray
    radius: float


class SphericalDelaunay:
    """保留可变的原生剖分与稳定站点号。

    projected 使用径向投影；direct 要求输入已经在指定球上（按 CGAL
    EPICK 球面判定），不自动挪位。两者都不静默接受过近站点。
    """

    def __init__(self, points, *, center=(0, 0, 0), radius=1, mode="projected"):
        from . import _spherical_triangulation_state as native

        if mode == "direct":
            backend = native.DirectSphericalTriangulation
        elif mode == "projected":
            backend = native.ProjectedSphericalTriangulation
        else:
            raise ValueError("Expected mode='projected' or 'direct'")
        self._native = backend(_coordinates(points), _coordinates(center, single=True), float(radius))

    def get_dimension(self):
        """返回 CGAL 球面仿射维数：空集 -2、单点 -1、两点 0、圆 1、完整 2。"""
        return self._native.get_dimension()

    def get_vertices(self):
        """返回 (稳定编号, 世界坐标)；删除后编号不会重新分配。"""
        return self._native.get_vertices()

    def get_topology(self):
        """返回三角面、邻接、边及分类：边类型 0 实边、1 轮廓、2 幽灵。"""
        return SphericalTopology(*self._native.get_topology())

    def get_location(self, point):
        """返回 (类别, 原生局部槽位, 面顶点号)；精确命中为 vertex，过近点单列。"""
        return self._native.get_location(_coordinates(point, single=True))

    def insert(self, point):
        """原生插入一点；精确重复返回已存在编号，过近点报错。"""
        return self._native.insert(_coordinates(point, single=True))

    def remove(self, vertex_id):
        """删除站点，使用原生球面更新而不是重建点集。"""
        self._native.remove(_one_id(vertex_id))

    def is_valid(self):
        """检查当前原生球面拓扑及 Delaunay 属性。"""
        return self._native.is_valid()

    def get_dual_chord(self, first, second):
        """返回原生欧氏三维对偶弦两端坐标。"""
        return self._native.get_dual_chord(_one_id(first), _one_id(second))

    def get_dual_arc(self, first, second):
        """返回原生球面 Voronoi 边；重合或对径端点时不存在唯一支撑圆。"""
        return SphericalArc(*self._native.get_dual_arc(_one_id(first), _one_id(second)))

    def get_primal_arc(self, first, second):
        """返回原生球面实边或轮廓边的圆弧，不把弦冒充弧。"""
        return SphericalArc(*self._native.get_primal_arc(_one_id(first), _one_id(second)))

    def get_conflicts(self, point):
        """对假设新站点返回 (冲突面, 腔边界边)，查询后清除原生临时标记。"""
        return self._native.get_conflicts(_coordinates(point, single=True))

    def get_voronoi_vertex(self, face, *, on_sphere=True):
        """默认返回原生球面 Voronoi 顶点，on_sphere=False 返回欧氏三维对偶点。"""
        return self._native.get_voronoi_vertex(_ids(face, 3), bool(on_sphere))
