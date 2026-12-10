"""Bolza 属二曲面的周期双曲 Delaunay，不是普通单位圆内剖分。"""
from typing import NamedTuple

import numpy as np


class BolzaTriangulation(NamedTuple):
    """基本八边形内的顶点、闭合商曲面拓扑，以及每面的局部圆盘坐标。"""

    vertices: np.ndarray
    vertex_sources: np.ndarray
    input_vertices: np.ndarray
    faces: np.ndarray
    neighbors: np.ndarray
    neighbor_sides: np.ndarray
    lifted_faces: np.ndarray


def get_bolza_delaunay(points):
    """计算固定 Bolza 曲面上的周期剖分，使用原生 CGAL CORE 模块。

    points 为 (N,2) float64，必须严格位于基本八边形内部，而非仅位于
    单位圆内。八边形的边界点不自动归约；至多接受 4096 行。
    顶点前缀按用户点首次出现的次序索引，重复输入共享一个顶点。
    vertex_sources 指向首次出现的输入行，CGAL 为闭合拓扑保留的辅助点标
    为 -1；稀疏输入不可假定能移除全部辅助点。input_vertices 将每行
    输入映射到 vertices。
    faces (F,3) 给出商曲面上的顶点索引，neighbors 和 neighbor_sides
    给出各角对边的邻面及其对边编号。lifted_faces (F,3,2) 是各面经
    CGAL 周期等距变换后的浮点局部坐标；跨缝的相邻面不保证共用同一图幅。
    边为双曲测地线，不是欧氏线段。拓扑由 CORE 精确谓词判定，输出坐标
    仅作近似；不保证退化输入的对角线选择、面顺序或辅助点顺序跨版本不变。
    """
    p = np.asarray(points, dtype=np.float64, order="C")
    if p.ndim != 2 or p.shape[1] != 2 or len(p) > 4096 or not np.all(np.isfinite(p)):
        raise ValueError("Expected up to 4096 finite Bolza octagon points with shape (N, 2)")
    from sindre_cgal import _bolza_triangulation

    raw = _bolza_triangulation.triangulate(p)
    return BolzaTriangulation(*raw[:-1], raw[-1].reshape(-1, 3, 2))
