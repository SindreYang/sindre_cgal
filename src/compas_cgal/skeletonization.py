"""三角网格平均曲率流骨架。"""

import numpy as np
from compas.plugins import plugin

from compas_cgal import _skeletonization  # type: ignore

from ._mesh_query import _query_mesh_arrays
from .types import PolylinesNumpySkeleton
from .types import SkeletonVertexMapping
from .types import VerticesFaces

__all__ = ["get_mesh_skeleton_graph", "mesh_skeleton", "mesh_skeleton_with_mapping"]


def get_mesh_skeleton_graph(mesh: VerticesFaces) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    """返回骨架点 (K,3)、索引边 (L,2) 和逐骨架点的原顶点索引。

    输入必须为只有一个连通分量的封闭三角流形，无退化三角面和孤立输入点。
    若原生结果只有骨架点而没有边，也保留这些点；无对应输入的点返回空索引。
    保留 NumPy 原生输入格式；不是自相交检查，也不是三维中轴面重建。
    """
    V, F = _query_mesh_arrays(mesh)
    nodes, edges, offsets, source_ids = _skeletonization.get_mesh_skeleton_graph(V, F)
    return nodes, edges, np.split(source_ids, offsets[1:-1])


@plugin(category="mesh")
def mesh_skeleton(mesh: VerticesFaces) -> PolylinesNumpySkeleton:
    """以原有的端点坐标列表返回曲线骨架的边。"""
    nodes, edges, _ = get_mesh_skeleton_graph(mesh)
    return [(nodes[a].tolist(), nodes[b].tolist()) for a, b in edges]


@plugin(category="mesh")
def mesh_skeleton_with_mapping(mesh: VerticesFaces) -> tuple[PolylinesNumpySkeleton, SkeletonVertexMapping]:
    """以原有格式返回各骨架边的端点坐标及对应原顶点索引。"""
    nodes, edges, groups = get_mesh_skeleton_graph(mesh)
    return (
        [(nodes[a].tolist(), nodes[b].tolist()) for a, b in edges],
        [(groups[a].tolist(), groups[b].tolist()) for a, b in edges],
    )
