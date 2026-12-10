"""通过原生 HalfedgeDS 删除共面多边形间选定的共享边。"""

from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray


class CoplanarFaceJoinResult(NamedTuple):
    """合并后的面数组、输出面对应的原始行号及合并来源。"""

    face_offsets: NDArray[np.int32]
    face_vertices: NDArray[np.int32]
    source_face_indices: NDArray[np.int32]
    merged_from: NDArray[np.int32]


def join_coplanar_faces(vertices, face_offsets, face_vertices, edge):
    """删除选定内边，将两侧的简单共面多边形并为一面，不三角化。

    输入 (N,3) 坐标、面 CSR 偏移和角点索引，以及选定边的两个原始
    顶点行号。要求顶点有限、网格流形且绕序一致，不允许孤立点；
    只有选定的两面需要精确共面。允许非凸的合并结果及开放或封闭网格。
    如果合并会产生重复顶点、非简单轮廓或重叠，抛出 ValueError。

    所有顶点行号和未涉及面的绕序保持不变。合并面保留较小的原始
    面号，另一面从输出省略；用 source_face_indices 查询每个输出面的
    原始行号。merged_from 给出升序的两个原始面号。只检查局部几何，
    不验证整个网格的自交，也不改变与选定边无关的几何。
    """
    from ._halfedge_face_join import join_faces

    v = np.asarray(vertices, dtype=np.float64, order="C")
    if v.ndim != 2 or v.shape[1] != 3 or not np.isfinite(v).all():
        raise ValueError("Expected finite Nx3 vertices")
    o, f, e = np.asarray(face_offsets), np.asarray(face_vertices), np.asarray(edge)
    for data in (o, f, e):
        if data.ndim != 1 or data.dtype.kind not in "iu":
            raise ValueError("Expected one-dimensional integer face arrays and edge endpoints")
        if data.size and (int(data.min()) < 0 or int(data.max()) > np.iinfo(np.int32).max):
            raise ValueError("Index or offset exceeds the nonnegative int32 range")
    if e.size != 2:
        raise ValueError("Expected exactly two edge endpoints")
    return CoplanarFaceJoinResult(*join_faces(v, np.ascontiguousarray(o, dtype=np.int32), np.ascontiguousarray(f, dtype=np.int32), int(e[0]), int(e[1])))
