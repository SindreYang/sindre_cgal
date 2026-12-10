"""使用 CGAL 边折叠简化三角网格。"""

import numpy as np

from . import _surface_simplification
from ._mesh_query import _query_mesh_arrays

__all__ = ["simplify_mesh"]


def simplify_mesh(mesh, edge_ratio, *, preserve_boundary=True, feature_edges=None):
    """按目标边数比例减面，返回新的 (vertices, faces)。

    edge_ratio 是 (0, 1] 内的比例；受拓扑及保护边限制，可高于目标。
    默认保持开放边界的边和顶点位置。feature_edges 可指定额外保护的
    Kx2 原始顶点索引对（每一对必须是输入中的边）。
    输出索引重新编号，不返回原索引映射，不承诺消除或避免自交。
    """
    V, F = _query_mesh_arrays(mesh)
    edges = np.empty((0, 2), dtype=np.int32) if feature_edges is None else np.asarray(feature_edges)
    if edges.shape == (0,):
        edges = np.empty((0, 2), dtype=np.int32)
    if edges.ndim != 2 or edges.shape[1] != 2 or edges.dtype.kind not in "iu":
        raise ValueError("Expected Kx2 integer feature edge indices")
    if edges.size and (edges.min() < 0 or edges.max() >= len(V) or edges.max() > np.iinfo(np.int32).max):
        raise ValueError("Feature edge index out of range")
    return _surface_simplification.simplify(
        V, F, float(edge_ratio), bool(preserve_boundary), np.asarray(edges, dtype=np.int32, order="C")
    )
