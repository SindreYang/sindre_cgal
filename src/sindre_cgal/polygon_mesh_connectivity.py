"""CGAL Surface_mesh 多边形网格连通关系查询（无三角化）。"""

from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray


class PolygonMeshConnectivity(NamedTuple):
    """整型半边表、输入面环对照、顶点出边扇区。"""

    halfedges: NDArray[np.int32]
    face_halfedges: NDArray[np.int32]
    vertex_offsets: NDArray[np.int32]
    vertex_halfedges: NDArray[np.int32]


def get_polygon_mesh_connectivity(vertices, face_offsets, face_vertices):
    """查询三角面与任意多边形面混合网格的半边、面环、顶点扇区。

    vertices 为有限 (N,3) 坐标；每个面的有向顶点环为
    face_vertices[face_offsets[i]:face_offsets[i+1]]。不重复首点，不三角化，
    不焊接、不修补。允许边界、多个分量、孤立顶点和非平面多边形。
    拒绝重复顶点/面、共享边绕序不一致、非流形边及非流形顶点。
    这是组合拓扑查询，不检查共线、面交叉、平面性、坐标重复或自相交。

    halfedges 的六列为起点、终点、对边、下一半边、上一半边、左侧面；
    边界半边左侧面为 -1，其前后半边沿边界环。各半边号仅用于本次结果。
    face_halfedges 与输入 face_vertices 逐行对应，每个半边起自该行顶点。
    vertex_offsets/vertex_halfedges 表示每个输入顶点的有序出边环；
    孤立顶点的扇区为空。原始顶点和面行号不变。空网格使用 [0] 与 []。
    """
    from ._polygon_mesh_connectivity import get_connectivity

    v = np.asarray(vertices, dtype=np.float64, order="C")
    if v.ndim != 2 or v.shape[1] != 3 or not np.isfinite(v).all():
        raise ValueError("Expected finite Nx3 vertices")
    offsets = np.asarray(face_offsets)
    corners = np.asarray(face_vertices)
    if corners.shape == (0,) and isinstance(face_vertices, (list, tuple)):
        corners = np.empty(0, dtype=np.int32)
    if offsets.ndim != 1 or offsets.size == 0 or offsets.dtype.kind not in "iu":
        raise ValueError("Expected nonempty integer face offsets")
    if corners.ndim != 1 or corners.dtype.kind not in "iu":
        raise ValueError("Expected one-dimensional integer face vertex indices")
    capacity = np.iinfo(np.int32).max
    if len(v) > capacity or offsets.size > capacity or corners.size > capacity // 2:
        raise ValueError("Mesh exceeds the 32-bit halfedge capacity")
    if int(offsets.min()) < 0 or int(offsets.max()) > len(corners):
        raise ValueError("Face offset out of range")
    if corners.size and (int(corners.min()) < 0 or int(corners.max()) >= len(v)):
        raise ValueError("Face vertex index out of range")
    result = get_connectivity(v, np.ascontiguousarray(offsets, dtype=np.int32), np.ascontiguousarray(corners, dtype=np.int32))
    return PolygonMeshConnectivity(*result)
