"""使用 CGAL 边折叠简化三角网格。"""

from operator import index

import numpy as np

from . import _surface_simplification
from ._mesh_query import _query_mesh_arrays

__all__ = ["simplify_mesh"]


def simplify_mesh(mesh, edge_ratio=None, *, target_face_count=None, preserve_boundary=True, feature_edges=None):
    """按边数比例或目标面数减面，返回新的 (vertices, faces)。

    edge_ratio 是 (0, 1] 内保留的边数比例；target_face_count 是正整数，
    到达目标或更少面时停止。两者只能指定一个。一次折叠可能跨过目标，
    受拓扑及保护边限制也可能无法达到目标。
    默认保持开放边界的边和顶点位置。feature_edges 可指定额外保护的
    Kx2 原始顶点索引对（每一对必须是输入中的边）。
    输出索引重新编号，不返回原索引映射，不承诺消除或避免自交。
    """
    if (edge_ratio is None) == (target_face_count is None):
        raise ValueError("Specify exactly one of edge_ratio and target_face_count")
    if target_face_count is None:
        face_budget = -1
    else:
        if isinstance(target_face_count, (bool, np.bool_)):
            raise ValueError("target_face_count must be a positive 32-bit integer")
        try:
            face_budget = index(target_face_count)
        except TypeError as exc:
            raise ValueError("target_face_count must be a positive 32-bit integer") from exc
        if not 0 < face_budget <= np.iinfo(np.int32).max:
            raise ValueError("target_face_count must be a positive 32-bit integer")
    V, F = _query_mesh_arrays(mesh)
    edges = np.empty((0, 2), dtype=np.int32) if feature_edges is None else np.asarray(feature_edges)
    if edges.shape == (0,):
        edges = np.empty((0, 2), dtype=np.int32)
    if edges.ndim != 2 or edges.shape[1] != 2 or edges.dtype.kind not in "iu":
        raise ValueError("Expected Kx2 integer feature edge indices")
    if edges.size and (edges.min() < 0 or edges.max() >= len(V) or edges.max() > np.iinfo(np.int32).max):
        raise ValueError("Feature edge index out of range")
    return _surface_simplification.simplify(
        V, F, 1.0 if edge_ratio is None else float(edge_ratio), bool(preserve_boundary),
        np.asarray(edges, dtype=np.int32, order="C"), face_budget
    )
