"""使用 CGAL TDS_2 翻转既有平面三角剖分的指定内边。"""

from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray


class PlanarEdgeFlipResult(NamedTuple):
    """翻转后的面、对边邻面、变更行号和新对角线。"""

    faces: NDArray[np.int32]
    face_neighbors: NDArray[np.int32]
    affected_face_indices: NDArray[np.int32]
    replacement_edge: NDArray[np.int32]


def flip_planar_triangulation_edge(vertices, faces, edge):
    """只翻转既有二维三角剖分的一条内边，不重新三角化或移动顶点。

    需要有限且不同的 (N,2) 坐标、有且仅有一个简单外边界的连通圆盘、
    严格逆时针三角面。拒绝洞、退化面、重叠、非流形或孤立顶点。
    指定边的两个相邻三角面必须组成严格凸四边形；外轮廓不变。

    faces 只有受影响的两行替换；其它面的行号与顶点绕序均原样保留。
    face_neighbors[i,j] 是第 i 面中与其第 j 个顶点相对的边的邻面行号，
    外边界为 -1。返回升序变更面号与新对角线端点。此操作不保证 Delaunay。
    """
    from ._planar_edge_flip import flip_edge

    vertex_rows = np.asarray(vertices, dtype=np.float64, order="C")
    face_rows = np.asarray(faces)
    edge_ids = np.asarray(edge)
    if vertex_rows.ndim != 2 or vertex_rows.shape[1] != 2 or not np.isfinite(vertex_rows).all():
        raise ValueError("Expected finite Nx2 planar coordinates")
    if face_rows.ndim != 2 or face_rows.shape[1] != 3 or face_rows.dtype.kind not in "iu":
        raise ValueError("Expected Mx3 integer face indices")
    if edge_ids.shape != (2,) or edge_ids.dtype.kind not in "iu":
        raise ValueError("Expected exactly two integer edge endpoints")
    capacity = int(np.iinfo(np.int32).max) // 3
    if len(vertex_rows) > capacity or len(face_rows) > capacity:
        raise ValueError("Triangulation exceeds native capacity")
    for indices in (face_rows, edge_ids):
        if indices.size and (int(indices.min()) < 0 or int(indices.max()) >= len(vertex_rows)):
            raise ValueError("Vertex index out of range")
    return PlanarEdgeFlipResult(*flip_edge(vertex_rows, np.ascontiguousarray(face_rows, dtype=np.int32), int(edge_ids[0]), int(edge_ids[1])))
