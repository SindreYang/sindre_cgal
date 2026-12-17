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


class BolzaDelaunay2D:
    """保持同一原生 Bolza 周期剖分，以冻结的快照面号进行查询。"""

    def __init__(self, points):
        from sindre_cgal import _bolza_triangulation
        p = np.asarray(points, dtype=np.float64, order="C")
        if p.size == 0 and p.ndim == 1:
            p = p.reshape(0, 2)
        if p.ndim != 2 or p.shape[1] != 2:
            raise ValueError("Expected an (N,2) Bolza point array")
        self._native = _bolza_triangulation.BolzaState(p)

    def get_topology(self):
        """与批量接口同格式，面号仅属于这个持久剖分。"""
        raw = self._native.topology()
        return BolzaTriangulation(*raw[:-1], raw[-1].reshape(-1,3,2))

    def is_valid(self):
        """原生 Bolza 周期剖分有效性。"""
        return self._native.valid()

    def locate(self, point):
        """在基本八边形内定位并返回商曲面面号、角或对边号及站点号。"""
        kind, face, slot, vertices = self._native.locate(np.asarray(point,dtype=np.float64))
        return {"kind": ("vertex","edge","face")[kind], "face": face,
                "slot": slot, "site_ids": vertices}

    def get_conflicts(self, point):
        """原生冲突面行号，读查询不改变剖分。"""
        return self._native.conflicts(np.asarray(point,dtype=np.float64))

    def get_dual_face(self, face):
        """返回对应局部图幅中的原生双曲 Voronoi 对偶点。"""
        from operator import index
        return self._native.dual_face(index(face))

    def get_dual_edge(self, face, side):
        """保留原生有限对偶弧的解析支撑；邻对偶点转回当前图幅。"""
        from operator import index

        from sindre_cgal.hyperbolic_disk import _segment
        return _segment(self._native.dual_edge(index(face),index(side)))
