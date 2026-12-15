"""三角网格平均曲率流骨架。"""

from numbers import Integral
from numbers import Real

import numpy as np
from compas.plugins import plugin

from sindre_cgal import _skeletonization  # type: ignore

from ._mesh_query import _query_mesh_arrays
from .types import PolylinesNumpySkeleton
from .types import SkeletonVertexMapping
from .types import VerticesFaces

__all__ = ["get_mesh_skeleton_graph", "mesh_skeleton", "mesh_skeleton_with_mapping"]


def get_mesh_skeleton_graph(
    mesh: VerticesFaces, *, max_iterations: int = 500, area_variation_factor: float = 0.0001
) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    """返回骨架点 (K,3)、索引边 (L,2) 和逐骨架点的原顶点索引。

    输入必须为只有一个连通分量的封闭三角流形，无退化三角面和孤立输入点。
    若原生结果只有骨架点而没有边，也保留这些点；无对应输入的点返回空索引。
    保留 NumPy 原生输入格式；不是自相交检查，也不是三维中轴面重建。

    Args:
        mesh: 原网格顶点和三角面索引。
        max_iterations: 曲率流收缩的最多迭代轮数，范围 1–10000，默认 500。
        area_variation_factor: 面积变化除以原始面积低于此值时提前结束，
            范围 0–1，默认 0.0001。设为 0 禁用此提前结束条件。
    """
    if isinstance(max_iterations, (bool, np.bool_)) or not isinstance(max_iterations, Integral):
        raise ValueError("max_iterations must be an integer between 1 and 10000")
    if not 1 <= max_iterations <= 10000:
        raise ValueError("max_iterations must be between 1 and 10000")
    if isinstance(area_variation_factor, (bool, np.bool_)) or not isinstance(area_variation_factor, Real):
        raise ValueError("area_variation_factor must be finite and between 0 and 1")
    if not 0 <= area_variation_factor <= 1:
        raise ValueError("area_variation_factor must be finite and between 0 and 1")
    V, F = _query_mesh_arrays(mesh)
    nodes, edges, offsets, source_ids = _skeletonization.get_mesh_skeleton_graph(
        V, F, max_iterations=int(max_iterations), area_variation_factor=float(area_variation_factor)
    )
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
