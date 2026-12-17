"""球面上下包络与真实二次圆锥投影边。"""
from typing import NamedTuple

import numpy as np


class SphereEnvelopeProjection(NamedTuple):
    """原生 XY 投影拓扑及几何，面 0 是无穷外面。"""

    vertices: np.ndarray
    edges: np.ndarray
    degree: np.ndarray
    root_branch: np.ndarray
    coefficients: np.ndarray
    vertex_offsets: np.ndarray
    vertex_sources: np.ndarray
    edge_offsets: np.ndarray
    edge_sources: np.ndarray
    face_offsets: np.ndarray
    face_sources: np.ndarray


class SphereEnvelope3:
    """以 CGAL 圆锥 traits 按 z 求球面上下包络，而非离散网格包络。

    输入 (N,4) 为 (cx,cy,cz,r)，半径 r 必须大于零。内部精确；几何
    和查询高度转为 float64。上包络由绕 z=0 平面反射后的下包络获得。
    """

    def __init__(self, spheres, *, upper=False):
        from sindre_cgal import _sphere_envelope_3

        if not isinstance(upper, (bool, np.bool_)):
            raise TypeError("upper must be a boolean")
        a = np.asarray(spheres, dtype=np.float64, order="C")
        if a.shape == (0,):
            a = a.reshape(0, 4)
        if a.ndim != 2 or a.shape[1] != 4:
            raise ValueError("Expected spheres with shape (N, 4)")
        self._state = _sphere_envelope_3.SphereEnvelope3(a, bool(upper))

    def evaluate(self, xy):
        """返回 (z,dimension,offsets,source_ids)，无覆盖时 z=NaN、维数=-1。

        维数 0/1/2 分别是投影的顶点、边、面，并列时保留球面的原始行号。
        """
        a = np.asarray(xy, dtype=np.float64, order="C")
        if a.ndim != 2 or a.shape[1] != 2:
            raise ValueError("Expected coordinates with shape (N, 2)")
        return self._state.evaluate(a)

    def get_projected_geometry(self):
        """每边为 (start,end,left_face,right_face)，不将曲边替换为弦。

        一次边由端点确定；二次边系数是 (r,s,t,u,v,w)，对应
        r*x²+s*y²+t*x*y+u*x+v*y+w=0。root_branch 为固定 x 时按 y
        大小排序的根（-1较小，1较大；0表示无二根选择）。顶点、边和
        面保留源球面行号的 CSR；一次边的二次曲线系数用 NaN 占位。
        """
        return SphereEnvelopeProjection(*self._state.get_projected_geometry())
