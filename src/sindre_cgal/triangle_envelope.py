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
    upper=False 取最低、True 取最高。默认三角面在 XY 上须有非零面积；
    allow_vertical=True 时调用 CGAL 的垂直面原生分解，并在投影命中时
    取沿 z 方向的对应极值。退化三角形始终拒绝。
    """

    def __init__(self, vertices, faces, *, upper=False, allow_vertical=False):
        self._init(vertices, faces, (), upper, allow_vertical, False)

    @classmethod
    def from_xy_monotone(cls, vertices, faces, *, segments=(), upper=False):
        """使用 CGAL 的预分解入口，接收非垂直三角面及有 XY 投影的三维边。

        segments 为 (K,2) 的顶点索引。计算垂直片时，应先按需要的
        包络方向选好边。曲面来源先按 faces 行号，再按它们之后的
        segments 行号编号；不会在这个入口自动分解或重排输入。
        """
        obj = cls.__new__(cls)
        obj._init(vertices, faces, segments, upper, False, True)
        return obj

    def _init(self, vertices, faces, segments, upper, allow_vertical, xy_monotone):
        from sindre_cgal import _triangle_envelope

        if not isinstance(upper, (bool, np.bool_)) or not isinstance(allow_vertical, (bool, np.bool_)):
            raise TypeError("upper and allow_vertical must be booleans")
        v = _coordinate_rows(vertices, 3)

        def indices(a, width, name):
            a = np.asarray(a)
            if a.shape == (0,):
                a = a.astype(np.int32).reshape(0, width)
            if a.ndim != 2 or a.shape[1] != width or not np.issubdtype(a.dtype, np.integer):
                raise ValueError(f"Expected integral {name} indices with shape (M, {width})")
            if a.size and (a.min() < 0 or a.max() >= len(v) or a.max() > np.iinfo(np.int32).max):
                raise ValueError(f"{name.capitalize()} indices are out of range for vertices or int32")
            return np.asarray(a, dtype=np.int32, order="C")

        self._envelope = _triangle_envelope.TriangleEnvelope3(
            v, indices(faces, 3, "triangle"), bool(upper), bool(allow_vertical),
            xy_monotone, indices(segments, 2, "segment"),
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
