"""二维点与线段站点的欧氏及 L∞ Delaunay 对偶图。"""
import numpy as np


def _points(points):
    """规范化二维坐标数组。"""
    value = np.asarray(points, dtype=np.float64, order="C")
    if value.ndim != 2 or value.shape[1] != 2:
        raise ValueError("Expected point coordinates with shape (N, 2)")
    return value


class SegmentDelaunayGraph2:
    """构建可重复查询的点/线段图，输入点 (N,2)、线段 (M,2,2)。

    线段只允许在共同端点相接。相交、部分重叠、端点落在线段内部、
    独立点落在线段内部须由调用方先拆分；零长线段应改为点。
    完全重复（含反向）的线段/点共享图站点，但保留所有原始索引。
    不修改或引用调用方数组。metric="euclidean" 为欧氏距离，
    metric="linf" 为 Chebyshev 距离，线段内部取该度量下最短距离。
    两种度量用各自的原生 CGAL 图，站点索引合同相同。intersections=True
    才启用支持穿越和内点的原生拆分；非重复的正长度共线重叠仍拒绝。
    """

    def __init__(self, points=None, segments=None, *, metric="euclidean", intersections=False):
        if metric == "euclidean":
            if intersections:
                from sindre_cgal import _segment_delaunay_intersections_2 as native
            else:
                from sindre_cgal import _segment_delaunay as native
        elif metric == "linf":
            if intersections:
                from sindre_cgal import _segment_delaunay_linf_intersections_2 as native
            else:
                from sindre_cgal import _segment_delaunay_linf as native
        else:
            raise ValueError("Expected metric 'euclidean' or 'linf'")

        p = np.empty((0, 2)) if points is None else _points(points)
        s = np.empty((0, 2, 2)) if segments is None else np.asarray(
            segments, dtype=np.float64, order="C",
        )
        if s.ndim != 3 or s.shape[1:] != (2, 2):
            raise ValueError("Expected segment endpoints with shape (M, 2, 2)")
        self._graph = native.SegmentDelaunayGraph2(p, s.reshape(len(s), 4))
        self._metric = metric

    def get_sites(self):
        """返回 (sites, offsets, sources)，按站点行号对齐的坐标和压缩来源索引。

        sites 为 (S,4)，依次为 x0,y0,x1,y1；点站点两端相同。
        第 i 行的来源为 sources[offsets[i]:offsets[i+1]]，先编号原始点，
        再编号原始线段；隐式端点归属于含有它的原始线段。
        """
        return self._graph.get_sites()

    def get_edges(self):
        """返回图站点间 (E,2) 的排序去重邻接，不返回对偶边曲线或长度。"""
        return self._graph.get_edges()

    def get_nearest(self, queries):
        """返回各查询点的最近图站点行号；等距由 CGAL 选择，空图返回 -1。"""
        return self._graph.get_nearest(_points(queries))

    def is_valid(self):
        """执行原生 CGAL 图拓扑及几何有效性检查。"""
        return self._graph.is_valid()

    def get_voronoi(self):
        """L∞ 图直接返回 (对偶站点, 类型, CSR 节点偏移, 节点 XY, 两端方向)。

        类型 0/1/2 为有限链、带一端射线的链、带两端射线的链。方向四列
        依次为首端向外和末端向外的向量；无射线的端点方向为 NaN。
        不按屏幕范围裁剪或用折线近似其他类型的距离。
        """
        if self._metric != "linf":
            raise ValueError("This piecewise-linear Voronoi geometry is available only for metric='linf'")
        return self._graph.get_voronoi()

    def get_voronoi_topology(self):
        """当前无交欧氏图的 CGAL 点/线段 Voronoi 拓扑，不重复建输入图。"""
        from sindre_cgal.voronoi_2 import VoronoiTopology2

        if self._metric != "euclidean" or not hasattr(self._graph, "get_voronoi_topology"):
            raise ValueError("Voronoi topology adapter requires the nonintersecting Euclidean segment graph")
        return VoronoiTopology2(*self._graph.get_voronoi_topology())
