"""二维点站点的 CGAL Voronoi 图与定位。"""
from typing import NamedTuple

import numpy as np


class VoronoiGeometry(NamedTuple):
    """有限几何及原始站点的 NumPy 连接表。"""

    vertices: np.ndarray
    segments: np.ndarray
    rays: np.ndarray
    ray_directions: np.ndarray
    lines: np.ndarray
    line_geometry: np.ndarray
    representatives: np.ndarray
    vertex_site_offsets: np.ndarray
    vertex_sites: np.ndarray


def _points(value):
    """规范化二维点数组。"""
    points = np.asarray(value, dtype=np.float64, order="C")
    if points.ndim != 2 or points.shape[1] != 2:
        raise ValueError("Expected coordinates with shape (N, 2)")
    return points


class VoronoiDiagram2:
    """构建欧氏点站点 Voronoi 图，允许零个点或共线输入。

    重合点以原数组最早行号为代表；共圆产生的零长对偶边会消除。
    不裁剪射线或直线，不以虚拟的有限点表示无穷远顶点。
    """

    def __init__(self, points):
        from sindre_cgal import _voronoi_2

        self._diagram = _voronoi_2.VoronoiDiagram2(_points(points))

    def get_geometry(self):
        """返回 VoronoiGeometry；坐标 float64，索引 int32。

        vertices 为有限顶点 (V,2)。segments 每行为起止顶点与两个原始站点行号；
        rays 每行为有限起点与两个原始站点行号，其单位方向见 ray_directions。
        lines 每行为共线输入的一个中垂线对应的两个站点，line_geometry 每行
        (px,py,dx,dy) 提供准确构造后转 float64 的锚点及单位方向。
        representatives[i] 是原始输入第 i 点的代表。第 i 个有限顶点的全部
        等距站点在 vertex_sites[vertex_site_offsets[i]:vertex_site_offsets[i+1]]。
        """
        return VoronoiGeometry(*self._diagram.get_geometry())

    def locate(self, queries):
        """返回 (dimensions, offsets, site_ids)，查询全部等距最近代表站点。

        位置类型 2/1/0 分别为面内／边上／顶点，-1 表示没有站点。
        第 i 项查询的原始站点行号在 site_ids[offsets[i]:offsets[i+1]]，
        经过排序且不重复。按精确坐标判断平距，不引入吸附容差。
        """
        return self._diagram.locate(_points(queries))


class VoronoiTopology2(NamedTuple):
    """原生 Voronoi 半边连接，可遍历区域环，无无穷远占位点。

    halfedges 每行记录 (起点, 终点, 反向边, 后继边, 前驱边, 面)。
    无穷远起/终点为 -1。faces 每行是 (原对偶站点编号, 代表半边, 是否无界)。
    无半边的全平面面将代表半边记为 -1。面和顶点/边编号为本次快照编号。
    """

    vertices: np.ndarray
    halfedges: np.ndarray
    faces: np.ndarray


class EditableVoronoi2:
    """原生支持插点的二维点站点 Voronoi 会话；删除不在 CGAL 此适配器合同中。

    policy 可为 cached（默认去退化并缓存）、uncached（去退化但不缓存）
    或 identity（保留零长对偶边和真实重合拓扑顶点）。旧只读接口不变。
    """

    def __init__(self, points, *, policy="cached"):
        from sindre_cgal import _voronoi_mutation_2

        modes = {"cached": 0, "uncached": 1, "identity": 2}
        if not isinstance(policy, str) or policy not in modes:
            raise ValueError("Unknown native Voronoi degeneracy policy")
        self._diagram = _voronoi_mutation_2.EditableVoronoi2(_points(points), modes[policy])

    def insert(self, point):
        """通过原生适配器插点；返回新稳定站点 ID，重合点返回已有 ID。"""
        p = np.asarray(point, dtype=np.float64, order="C")
        if p.shape != (2,):
            raise ValueError("Expected one XY Voronoi site")
        return self._diagram.insert(p.reshape(1, 2))

    def get_representatives(self):
        """返回最初输入的重复点代表；后续插点编号直接由 insert 返回。"""
        return self._diagram.get_representatives()

    def get_topology(self):
        """返回独立的原生 Voronoi 半边快照。"""
        return VoronoiTopology2(*self._diagram.get_topology())

    def locate(self, queries):
        """返回与原接口同格式的 (位置维数, CSR 偏移, 原站点行号)。"""
        return self._diagram.locate(_points(queries))

    def is_valid(self):
        """执行原生适配器、对偶图及半边一致性验证。"""
        return self._diagram.is_valid()
