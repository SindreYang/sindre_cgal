"""二维线段/圆弧排列的精确构造、半边拓扑和查询。"""
from typing import NamedTuple

import numpy as np

from compas_cgal.planar_segments import _pairs


class CircularArrangementGeometry(NamedTuple):
    """有向半边、圆弧几何与来源数组。"""

    vertices: np.ndarray
    halfedges: np.ndarray
    edge_kinds: np.ndarray
    edge_circles: np.ndarray
    face_count: int
    edge_source_offsets: np.ndarray
    edge_sources: np.ndarray


class CircularArrangement2:
    """构造混合线段和圆弧的排列，不对圆弧采样。

    segments 为 (N,2,2)，arcs 为 (M,3,2)；三行依次是起点、
    弧上一点、终点。中点确定大/小弧与走向，不接受共线、重复点。
    不直接收整圆或零长线段；整圆请提供同圆的两段半圆。
    原始行号先记 N 条线段，再记 M 条圆弧；交、切和重叠都保留来源。
    """

    def __init__(self, segments=None, arcs=None):
        from compas_cgal import _circular_arrangement

        s = np.empty((0,4),dtype=np.float64) if segments is None else _pairs(segments)
        a = np.empty((0,3,2),dtype=np.float64) if arcs is None else np.asarray(arcs,dtype=np.float64,order="C")
        if a.ndim != 3 or a.shape[1:] != (3,2):
            raise ValueError("Expected circular arcs with shape (M, 3, 2)")
        self._arrangement = _circular_arrangement.CircularArrangement2(s,a.reshape(len(a),6))

    def get_geometry(self):
        """返回有限顶点、完整半边连通、按无向边编号的曲线种类和来源。

        半边列为 (start,end,twin,next,prev,left_face)；无向边 i 的两个
        半边是 2*i 和 2*i+1。edge_kinds[i] 为 0=直段、+1=逆时针弧、
        -1=顺时针弧，相对于半边 2*i 的端点顺序；另一方向符号取反。
        edge_circles[i] 为 (cx,cy,r)，直线为 NaN。原始圆弧可能被分成
        x 单调片；来源在 edge_sources[edge_source_offsets[i]:edge_source_offsets[i+1]]。
        面 0 为无穷外面；next/prev 链保留外边界和内边界。内部精确计算，
        输出几何为 float64；相异顶点无法在 float64 区分时拒绝输出。
        """
        return CircularArrangementGeometry(*self._arrangement.get_geometry())

    def locate(self, xy):
        """返回 (cells,offsets,source_ids)，cells 行为 (维数,编号)。

        维数 0/1/2 对应顶点/无向边/面。来源按对应原输入行号排序；面没有来源。
        原坐标必须恰好在曲线上才命中边，不吸附到近似的输出顶点。
        """
        q=np.asarray(xy,dtype=np.float64,order="C")
        if q.ndim != 2 or q.shape[1] != 2:
            raise ValueError("Expected query coordinates with shape (N, 2)")
        return self._arrangement.locate(q)
