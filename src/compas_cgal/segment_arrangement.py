"""二维线段排列的半边拓扑和位置查询。"""
from typing import NamedTuple

import numpy as np

from compas_cgal.planar_segments import _pairs


class SegmentArrangementGeometry(NamedTuple):
    """排列图的坐标和整型连接表。"""

    vertices: np.ndarray
    halfedges: np.ndarray
    face_count: int
    cycle_info: np.ndarray
    cycle_offsets: np.ndarray
    cycle_halfedges: np.ndarray
    edge_source_offsets: np.ndarray
    edge_sources: np.ndarray


class SegmentArrangement2:
    """从 (N,2,2) 线段建立原生 CGAL 二维排列。

    相交和重叠会自动切分，保留每条子段的所有原始线段行号；
    重复、反向和部分重叠不会丢来源。不允许零长线段或隐式孤点。
    内部精确构造，输出顶点为 float64；精确不同的顶点若坍缩则抛异常。
    """

    def __init__(self, segments):
        from compas_cgal import _segment_arrangement

        self._arrangement = _segment_arrangement.SegmentArrangement2(_pairs(segments))

    def get_geometry(self):
        """返回顶点、全半边、面数量、边界环和源线段 CSR。

        halfedges 每行 (start,end,twin,next,prev,left_face)。无向边 i 的两条
        半边为 2*i 和 2*i+1。面 0 是无穷外面，其余为有界面；
        cycle_info 每行 (face,inner)，inner=0 为外边界，1 为内边界。
        环对应有序半边编号在 cycle_halfedges[cycle_offsets[i]:cycle_offsets[i+1]]。
        断开的挂边也可形成内环；内环不一律等同于有面积的孔。
        无向边 i 的原始来源在 edge_sources[edge_source_offsets[i]:edge_source_offsets[i+1]]。
        """
        return SegmentArrangementGeometry(*self._arrangement.get_geometry())

    def locate(self, xy):
        """返回 (locations, offsets, source_ids)，形状分别 (N,2)、(N+1,)、一维。

        locations 每行 (dimension,index)，0/1/2 分别查到顶点、无向边或面。
        查询用精确坐标，不吸附。顶点汇总全部入射边来源，边返回其原始线段，
        面的来源列表为空。
        """
        q = np.asarray(xy, dtype=np.float64, order="C")
        if q.ndim != 2 or q.shape[1] != 2:
            raise ValueError("Expected coordinates with shape (N, 2)")
        return self._arrangement.locate(q)
