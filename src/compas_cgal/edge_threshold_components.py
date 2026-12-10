"""显式几何边图的长度阈值连通分组。"""

import numpy as np


def get_edge_threshold_components(vertices, edges, radii):
    """按距离阈值过滤原有无向边并返回 (labels, sizes)。

    vertices 为有限 (N,2) 或 (N,3)；edges 为 (M,2) 整数端点行号。
    对每个非负有限半径，只保留长度不超过该值的输入边，不自动连接
    空间相邻点。调用方可传单一半径或一维批量半径（保留输入顺序）。

    labels 是每点所属连通分量最小原行号，sizes 是该分量的顶点数。
    单阈值返回两个 (N,) int32 数组，批量返回 (T,N)。孤立点的标签
    是自身、大小为 1；重边、自环不影响结果。按输入 float64 的精确
    值比较平方距离，包含等长边，不使用容差。输入数组不变。
    """
    from compas_cgal import _edge_threshold_components

    v = np.asarray(vertices, dtype=np.float64, order="C")
    if v.ndim != 2 or v.shape[1] not in (2, 3) or len(v) > np.iinfo(np.int32).max:
        raise ValueError("Expected (N,2) or (N,3) geometric vertices")
    e = np.asarray(edges)
    if e.shape == (0,):
        e = np.empty((0, 2), dtype=np.int32)
    if e.ndim != 2 or e.shape[1] != 2 or e.dtype.kind not in "iu":
        raise ValueError("Expected (M,2) integer edges")
    if e.size and (e.min() < 0 or e.max() >= len(v)):
        raise ValueError("Geometric edge index out of range")
    r = np.asarray(radii, dtype=np.float64, order="C")
    if r.ndim > 1:
        raise ValueError("Expected a scalar or one-dimensional threshold array")
    labels, sizes = _edge_threshold_components.compute(
        v, np.asarray(e, dtype=np.int32, order="C"), r.reshape(-1),
    )
    return (labels[0], sizes[0]) if r.ndim == 0 else (labels, sizes)
