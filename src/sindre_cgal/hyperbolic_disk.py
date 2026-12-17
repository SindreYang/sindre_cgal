"""CGAL 原生有状态 Poincaré 圆盘剖分与解析测地线。"""
from operator import index

import numpy as np


def _native(traits):
    if traits == "circular":
        from sindre_cgal import _hyperbolic_disk
        return _hyperbolic_disk
    if traits == "exact_sqrt":
        from sindre_cgal import _hyperbolic_disk_sqrt
        return _hyperbolic_disk_sqrt
    raise ValueError("traits must be circular or exact_sqrt")


def _points(points):
    p = np.asarray(points, dtype=np.float64, order="C")
    if p.size == 0 and p.ndim == 1:
        p = p.reshape(0, 2)
    if p.ndim != 2 or p.shape[1] != 2:
        raise ValueError("Expected a finite disk coordinate matrix of shape (N,2)")
    return p


def _segment(data):
    kind, endpoints, center, radius_squared = data
    return {
        "kind": ("diameter", "circle", "point")[kind],
        "endpoints": endpoints,
        "center": center if kind == 1 else None,
        "radius_squared": radius_squared if kind == 1 else None,
    }


class HyperbolicDelaunay2:
    """圆盘原生 Delaunay 状态。向边界外的理想点仅在特定原生对偶中作为输出。"""

    def __init__(self, points=(), *, traits="circular"):
        self._native = _native(traits).Disk2(_points(points))

    def insert(self, points):
        """返回输入行对应的稳定站点号；与已有坐标相同的站点沿用旧号。"""
        return self._native.insert(_points(points))

    def remove(self, ids):
        """移除当前的稳定站点 ID，批量验证，不复用已经删除的 ID。"""
        values = np.asarray(ids)
        if values.ndim != 1 or values.dtype.kind not in "iu" or (
            values.size and (values.min() < 0 or values.max() > np.iinfo(np.int32).max)
        ):
            raise ValueError("Expected stable integer station IDs")
        self._native.remove(np.asarray(values, dtype=np.int32))

    def get_topology(self):
        """原生面与边按当前快照编号；其顶点条目仍为稳定站点 ID。"""
        ids, points, faces, edges = self._native.topology()
        return {"site_ids": ids, "points": points, "faces": faces, "edges": edges}

    def locate(self, point):
        """用原生双曲谓词分类定位，返回当前面行号和稳定站点号。"""
        kind, face, vertices = self._native.locate(np.asarray(point, dtype=np.float64))
        return {"kind": ("vertex","edge","face","outside_hull","outside_affine_hull")[kind],
                "face": face, "site_ids": vertices}

    def get_dual_vertex(self, face):
        """查询原生双曲 Voronoi 面中心。"""
        return self._native.dual_vertex(index(face))

    def get_dual_edge(self, edge):
        """查询原生双曲对偶边，保留解析圆弧、直径或共点判定。"""
        return _segment(self._native.dual_edge(index(edge)))

    def is_valid(self):
        """运行 CGAL 原生状态有效性谓词。"""
        return self._native.valid()


def get_geodesic(start, end, *, traits="circular"):
    """圆盘两点的原生双曲测地线，不用直线折段逼近。"""
    return _segment(_native(traits).geodesic(
        np.asarray(start, dtype=np.float64), np.asarray(end, dtype=np.float64)
    ))


def get_geodesic_triangle(points, *, traits="circular"):
    """三非共线圆盘点的三个解析原生双曲测地边。"""
    return [_segment(p) for p in _native(traits).triangle(_points(points))]
