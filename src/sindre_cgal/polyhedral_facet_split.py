"""在保留其他面编号的情况下，沿指定合法对角线拆分凸多边形面。"""
from operator import index

import numpy as np


def _ids(values):
    raw = np.asarray(values)
    if raw.ndim != 1 or raw.dtype.kind not in "iu":
        raise ValueError("Expected 1D integer face CSR arrays")
    if raw.size and (raw.min() < 0 or raw.max() > np.iinfo(np.int32).max):
        raise ValueError("Face indices must fit int32")
    return np.asarray(raw, dtype=np.int32, order="C")


def split_polyhedral_facet(vertices, face_offsets, face_vertices, facet_id, endpoint_a, endpoint_b):
    """返回新面的 CSR 偏移、角点索引和各面的原始行号。

    顶点和非目标面不改变；目标面替换为一侧，另一侧追加在末尾。
    只支持严格凸、平面的目标面和其非相邻原始顶点；输入表面必须有一致绕序和流形邻接。
    不进行全局几何交叠修复或重新三角化。
    """
    from ._polyhedral_facet_split import split

    points = np.asarray(vertices, dtype=np.float64, order="C")
    if points.ndim != 2 or points.shape[1] != 3:
        raise ValueError("Expected Nx3 vertex coordinates")
    return split(points, _ids(face_offsets), _ids(face_vertices), index(facet_id), index(endpoint_a), index(endpoint_b))
