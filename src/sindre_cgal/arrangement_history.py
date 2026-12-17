"""带原曲线历史及开放边界的二维线性排列。"""
from typing import NamedTuple

import numpy as np


class ArrangementHistoryGeometry(NamedTuple):
    """当前排列快照，拓扑索引在编辑后需要重新读取。"""

    vertices: np.ndarray
    primitives: np.ndarray
    halfedges: np.ndarray
    unbounded_faces: np.ndarray


class ArrangementCurveHistory(NamedTuple):
    """原曲线与当前无向边之间的双向 CSR。"""

    curve_ids: np.ndarray
    curves: np.ndarray
    edge_curve_offsets: np.ndarray
    edge_curve_ids: np.ndarray
    curve_edge_offsets: np.ndarray
    curve_edge_ids: np.ndarray


class ArrangementOverlay(NamedTuple):
    """叠加结果以及叠加时刻结果与左右输入的拓扑关系。"""

    arrangement: "ArrangementHistory2"
    curve_origins: np.ndarray
    vertex_origins: np.ndarray
    edge_origins: np.ndarray
    face_origins: np.ndarray


def _rows(values, ncols, name):
    rows = np.asarray(values, dtype=np.float64, order="C")
    if rows.shape == (0,):
        rows = rows.reshape(0, ncols)
    if rows.ndim != 2 or rows.shape[1] != ncols:
        raise ValueError(f"{name} must have shape (N, {ncols})")
    return rows


class ArrangementHistory2:
    """原生 CGAL 可编辑二维排列，支持线段、射线、直线及独立点。

    曲线采用递增、不会重复使用的原曲线 ID。点、边、面索引属于当前
    拓扑快照，不可跨编辑保留。内部为精确构造；导出的坐标为 float64。
    """

    def __init__(self, curves=(), *, points=()):
        from sindre_cgal import _arrangement_history_2

        self._state = _arrangement_history_2.ArrangementHistory2()
        self.insert_curves(curves)
        self.insert_points(points)

    def insert_curves(self, curves):
        """插入 (N,5) 曲线 (种类, x0, y0, x1, y1)，返回原曲线 ID。

        种类 0 为两点间线段，1 为从第一点穿过第二点的射线，2 为穿过
        两点的无限直线。交叉、共线重叠及重复曲线均保留其原来源。
        """
        return self._state.insert_curves(_rows(curves, 5, "curves"))

    def insert_points(self, points):
        """插入 (N,2) 点，落在边内时切开原有边，否则可创建孤立点。"""
        self._state.insert_points(_rows(points, 2, "points"))

    def remove_curve(self, curve_id):
        """移除原曲线，保留共享边和显式插入的点，合并兼容的相邻边。

        返回原生移除的无向边数量，不包含因后续合并而消失的边。
        """
        return self._state.remove_curve(curve_id)

    def get_geometry(self):
        """导出有限顶点、无向边几何、半边拓扑和各面的无界标记。

        半边每行是 (start,end,twin,next,prev,left_face)，无向边 i 对应
        半边 2*i、2*i+1，开放端点及无限边框的虚拟相邻边用 -1 表示。
        线段几何使用端点，射线/直线使用 (锚点, 方向向量)，不作有限截断。
        """
        return ArrangementHistoryGeometry(*self._state.get_geometry())

    def get_history(self):
        """查询边→原曲线及原曲线→诱导边两份 CSR，原曲线按 ID 升序。"""
        return ArrangementCurveHistory(*self._state.get_history())

    def locate(self, xy):
        """定位 (N,2) 点，返回 (维数, 索引)，维数 0/1/2 为点/无向边/面。"""
        return self._state.locate(_rows(xy, 2, "xy"))

    def overlay(self, other):
        """返回原生叠加结果，两个输入不变。

        原曲线来源每行 (结果 ID, 左0/右1, 输入曲线 ID)。点、边及面来源
        每行 (左侧维数, 左侧索引, 右侧维数, 右侧索引)，属于叠加时的快照。
        拓扑在无穷处的虚拟索引为 -1。
        """
        if not isinstance(other, ArrangementHistory2):
            raise TypeError("other must be ArrangementHistory2")
        state, *sources = self._state.overlay(other._state)
        result = object.__new__(ArrangementHistory2)
        result._state = state
        return ArrangementOverlay(result, *sources)

    def is_valid(self):
        """检查原生 CGAL 排列的嵌入和拓扑有效性。"""
        return self._state.is_valid()
