"""抽象多边形反向侧边粘接的 CGAL 组合拓扑。"""
from typing import NamedTuple

import numpy as np


class GluedPolygonTopology(NamedTuple):
    """侧边和整体拓扑；所有索引/计数为 int32。"""

    halfedges: np.ndarray
    components: np.ndarray
    boundary_offsets: np.ndarray
    boundary_halfedges: np.ndarray
    boundary_components: np.ndarray


def _indices(values, ndim):
    """检查维度、整数类型和 int32 范围，避免静默截断。"""
    rows = np.asarray(values)
    if rows.shape == (0,):
        return np.empty((0,) if ndim == 1 else (0,2),dtype=np.int32)
    if rows.ndim != ndim or not np.issubdtype(rows.dtype, np.integer):
        raise ValueError("Expected integral side counts or side pairs")
    if rows.size and (rows.min() < 0 or rows.max() > np.iinfo(np.int32).max):
        raise ValueError("Side counts and indices must be in non-negative int32 range")
    return np.require(rows, dtype=np.int32, requirements=("C","A"))


def analyze_polygon_edge_gluings(side_counts, pairings=None):
    """按需反向粘接抽象多边形的侧边，返回商曲面拓扑。

    side_counts 为每片（至少三条边）的局部顺序；将各片的边顺次展平编号。
    pairings 为 (K,2)，成对把一条边的起点接到另一边的终点、反之亦然。
    边不能自配或重复配对；允许同一面内配对（如环面），未配对边成为边界。
    不提供同向/扭转粘接，也不按位置焊接不相关的顶点。无输入时结果为空。

    halfedges 每行为 (start_vertex, end_vertex, edge, face, component, twin, next)，
    按原始侧边行号排列，边界的 twin=-1；next 沿原面边界。顶点、边及连通分量
    按其中最早出现的侧边编号排序。components 每行 (V,E,F,B,chi,genus)。
    第 i 个有向边界环见 boundary_halfedges[boundary_offsets[i]:boundary_offsets[i+1]]；
    boundary_components[i] 对应其分量。原生轨道、反配对、边界及各顶点的面角链均校验。
    这是坐标无关的可定向曲面拓扑，不保证可无自交地嵌入三维。
    """
    from compas_cgal import _polygon_gluings

    counts = _indices(side_counts, 1)
    ps = np.empty((0,2),dtype=np.int32) if pairings is None else _indices(pairings,2)
    if ps.shape[1] != 2:
        raise ValueError("Expected side pairings with shape (N, 2)")
    return GluedPolygonTopology(*_polygon_gluings.analyze(counts,ps))
