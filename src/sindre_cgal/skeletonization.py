"""三角网格平均曲率流骨架。"""

from numbers import Integral
from numbers import Real
from operator import index

import numpy as np
from compas.plugins import plugin

from sindre_cgal import _skeletonization  # type: ignore

from ._mesh_query import _query_mesh_arrays
from .types import PolylinesNumpySkeleton
from .types import SkeletonVertexMapping
from .types import VerticesFaces

__all__ = ["SkeletonizationSolver", "get_mesh_skeleton_graph", "mesh_skeleton", "mesh_skeleton_with_mapping"]


def get_mesh_skeleton_graph(
    mesh: VerticesFaces, *, max_iterations: int = 500, area_variation_factor: float = 0.0001,
    quality_speed_tradeoff=None, is_medially_centered=None, medially_centered_speed_tradeoff=None,
    min_edge_length=None, max_triangle_angle=None,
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
    overrides = (quality_speed_tradeoff, is_medially_centered, medially_centered_speed_tradeoff,
                 min_edge_length, max_triangle_angle)
    if any(value is not None for value in overrides):
        solver = SkeletonizationSolver(
            mesh, max_iterations=max_iterations, area_variation_factor=area_variation_factor,
            quality_speed_tradeoff=0.1 if quality_speed_tradeoff is None else quality_speed_tradeoff,
            is_medially_centered=True if is_medially_centered is None else is_medially_centered,
            medially_centered_speed_tradeoff=(0.2 if medially_centered_speed_tradeoff is None
                                              else medially_centered_speed_tradeoff),
            min_edge_length=min_edge_length,
            max_triangle_angle=110. if max_triangle_angle is None else max_triangle_angle,
        )
        solver.contract_until_convergence()
        return solver.get_skeleton_graph()
    max_iterations, area_variation_factor = _stopping(max_iterations, area_variation_factor)
    v, f = _query_mesh_arrays(mesh)
    return _with_groups(_skeletonization.get_mesh_skeleton_graph(
        v, f, max_iterations=max_iterations, area_variation_factor=area_variation_factor,
    ))


def _with_groups(arrays):
    vertices, connectivity, offsets, source_ids = arrays
    return vertices, connectivity, np.split(source_ids, offsets[1:-1])


def _stopping(max_iterations, area_variation_factor):
    """校验原生收敛参数，保留既有数值范围。"""
    if isinstance(max_iterations, (bool, np.bool_)) or not isinstance(max_iterations, Integral):
        raise ValueError("max_iterations must be an integer between 1 and 10000")
    if not 1 <= max_iterations <= 10000:
        raise ValueError("max_iterations must be between 1 and 10000")
    if isinstance(area_variation_factor, (bool, np.bool_)) or not isinstance(area_variation_factor, Real):
        raise ValueError("area_variation_factor must be finite and between 0 and 1")
    if not 0 <= area_variation_factor <= 1:
        raise ValueError("area_variation_factor must be finite and between 0 and 1")
    return int(max_iterations), float(area_variation_factor)


def _parameter(value, name, *, inclusive_zero=False):
    """拒绝布尔、非有限值和负阈值。"""
    if (not isinstance(value, Real) or isinstance(value, (bool, np.bool_))
            or not np.isfinite(float(value)) or value < 0 or (value == 0 and not inclusive_zero)):
        raise ValueError(f"{name} must be finite and {'nonnegative' if inclusive_zero else 'positive'}")
    return float(value)


class SkeletonizationSolver:
    """在同一个原生 CGAL 平均曲率流对象上执行独立阶段。

    阈值的角为度，边长按输入坐标单位。medial 控制是否吸向中轴近似，
    两个权重采用 CGAL 定义，不是归一化比例。默认沿用 CGAL 的 110°
    分裂阈值、原始包围盒对角线长度的 0.002 倍坍缩阈值及开启居中。
    使用居中时，先调用几何收缩再改变局部拓扑。
    """

    def __init__(self, mesh, *, max_iterations=500, area_variation_factor=0.0001,
                 quality_speed_tradeoff=0.1, is_medially_centered=True,
                 medially_centered_speed_tradeoff=0.2, min_edge_length=None,
                 max_triangle_angle=110.):
        max_iterations, area_variation_factor = _stopping(max_iterations, area_variation_factor)
        if not isinstance(is_medially_centered, (bool, np.bool_)):
            raise TypeError("is_medially_centered must be boolean")
        quality = _parameter(quality_speed_tradeoff, "quality_speed_tradeoff")
        medial_weight = _parameter(medially_centered_speed_tradeoff, "medially_centered_speed_tradeoff",
                                   inclusive_zero=True)
        min_length = (-1. if min_edge_length is None
                      else _parameter(min_edge_length,"min_edge_length", inclusive_zero=True))
        angle = _parameter(max_triangle_angle, "max_triangle_angle")
        if not 90. < angle <= 180.:
            raise ValueError("max_triangle_angle must be greater than 90 and at most 180 degrees")
        v, f = _query_mesh_arrays(mesh)
        self._n = len(v)
        self._solver = _skeletonization._StagedSkeletonization(
            v, f, max_iterations, area_variation_factor, bool(is_medially_centered),
            quality, medial_weight, min_length, angle,
        )

    def set_fixed_vertices(self, fixed_vertex_indices):
        """在重网格前固定原始顶点；仅用于后续几何收缩与中间曲面。"""
        rows = np.asarray(fixed_vertex_indices, dtype=object)
        if rows.ndim != 1:
            raise ValueError("Expected one-dimensional fixed vertex indices")
        ids = np.empty(len(rows),dtype=np.int32)
        for i, value in enumerate(rows):
            try:
                if isinstance(value, (bool, np.bool_)):
                    raise TypeError
                row = index(value)
            except TypeError:
                raise ValueError("Fixed vertex indices must be integers") from None
            if not 0 <= row < self._n:
                raise ValueError("Fixed vertex index out of range")
            ids[i] = row
        self._solver.set_fixed_vertices(ids)

    def contract_geometry(self):
        """执行一次原生几何收缩，不进行边坍缩、拆面或退化处理。"""
        self._solver.contract_geometry()

    def contract(self):
        """执行一次完整的原生收缩、局部重网格及退化检测。"""
        self._solver.contract()

    def collapse_edges(self):
        """独立执行原生短边坍缩并返回坍缩数量。"""
        return self._solver.collapse_edges()

    def split_faces(self):
        """独立执行原生大角度拆面并返回拆分数量。"""
        return self._solver.split_faces()

    def detect_degeneracies(self):
        """独立执行退化检测，返回原生新增固定顶点数量。"""
        return self._solver.detect_degeneracies()

    def contract_until_convergence(self):
        """执行原生迭代直至收敛或达到最大迭代数；不允许手工固定点。"""
        self._solver.contract_until_convergence()

    def get_meso_skeleton(self):
        """返回新复制的中间三角曲面和逐顶点原始行号映射。"""
        return _with_groups(self._solver.get_meso_skeleton())

    def get_skeleton_graph(self):
        """从当前中间曲面提取索引骨架图，不额外执行收缩。"""
        return _with_groups(self._solver.get_skeleton_graph())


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
