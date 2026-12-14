"""三维三角形的按 XY 投影计算的上下包络。"""
from typing import NamedTuple

import numpy as np


class EnvelopeProjection(NamedTuple):
    """XY 投影图的顶点、边邻接和源面索引。"""

    vertices: np.ndarray
    edges: np.ndarray
    face_source_offsets: np.ndarray
    face_sources: np.ndarray
    edge_source_offsets: np.ndarray
    edge_sources: np.ndarray


def _coordinate_rows(value, width):
    """规范化坐标形状，有限检查由原生层完成。"""
    result = np.asarray(value, dtype=np.float64, order="C")
    if result.ndim != 2 or result.shape[1] != width:
        raise ValueError(f"Expected coordinates with shape (N, {width})")
    return result


class TriangleEnvelope3:
    """由一组三维三角形建立按 z 取极值的原生 CGAL 包络图。

    vertices 为 (N,3)；faces 为 (M,3) 原始三角面顶点索引，不要求网格封闭。
    upper=False 取最低、True 取最高。所有输入三角面在 XY 上都须有非零面积；
    不自动改变垂直/退化三角面的几何含义。允许相交、重叠、连通分量或孔洞。
    """

    def __init__(self, vertices, faces, *, upper=False):
        from sindre_cgal import _triangle_envelope

        if not isinstance(upper, (bool, np.bool_)):
            raise TypeError("upper must be a boolean")
        v = _coordinate_rows(vertices, 3)
        f = np.asarray(faces)
        if f.ndim != 2 or f.shape[1] != 3 or not np.issubdtype(f.dtype, np.integer):
            raise ValueError("Expected integral triangle indices with shape (M, 3)")
        if f.size and (f.min() < 0 or f.max() >= len(v) or f.max() > np.iinfo(np.int32).max):
            raise ValueError("Triangle indices are out of range for vertices or int32")
        self._envelope = _triangle_envelope.TriangleEnvelope3(
            v, np.asarray(f, dtype=np.int32, order="C"), bool(upper),
        )

    def evaluate(self, xy):
        """返回 (z, dimension, source_offsets, source_ids)。

        dimension=2/1/0 表示包络投影的面内/边上/顶点。无覆盖时
        dimension=-1、z=NaN，原始面列表为空。平值时保留全部原始面行号。
        """
        return self._envelope.evaluate(_coordinate_rows(xy, 2))

    def get_projected_geometry(self):
        """二维顶点和每边 (start,end,left_face,right_face)，左/右依起止方向。

        图面 0 为无穷外面；有界未覆盖面（例如孔洞）也保留，来源为空。
        第 i 个图面/边的源三角面索引由 offsets[i]:offsets[i+1] 表示。
        不是三维曲面或封闭网格；不能把 XY 边界当成立体围合边界。
        """
        return EnvelopeProjection(*self._envelope.get_projected_geometry())

    def get_projected_vertex_sources(self):
        """返回 (offsets, source_ids)，顺序与投影图 vertices 一致。

        每个顶点的原始三角面行号为 source_ids[offsets[i]:offsets[i+1]]，
        包括并列的全部来源。空图返回 offsets=[0] 和空索引数组。
        不改变 get_projected_geometry 的返回字段。
        """
        return self._envelope.get_projected_vertex_sources()
