"""CGAL 四面体体网格处理。"""

from operator import index

import numpy as np


def _constraint_indices(values, upper, name, *, width=None, require_nonempty=False):
    """校验整数索引、保持输入行号并拒绝转换前溢出。"""
    shape = (0,) if width is None else (0, width)
    if values is None:
        return np.empty(shape, dtype=np.int32)
    # 保留元素类型，不将整数和混入的布尔值一并提升为整数。
    items = np.asarray(values, dtype=object)
    if items.shape == (0,) and width is not None:
        items = items.reshape(shape)
    if (items.ndim != (1 if width is None else 2)
            or (width is not None and items.shape[1] != width)):
        raise ValueError(f"Invalid shape for {name}")
    if require_nonempty and not items.size:
        raise ValueError(f"Expected nonempty {name}")
    rows = np.empty(items.shape, dtype=np.int32)
    for i, value in enumerate(items.flat):
        if isinstance(value, (bool, np.bool_)):
            raise ValueError(f"Expected integer {name}, not booleans")
        try:
            row = index(value)
        except TypeError as exc:
            raise ValueError(f"Expected integer {name}") from exc
        if not 0 <= row < upper:
            raise ValueError(f"Index out of range for {name}")
        rows.flat[i] = row
    return rows


def remesh_tetrahedra(vertices, tetrahedra, target_edge_length=None, *,
                     labels=None, iterations=1, remesh_boundaries=False,
                     fixed_vertex_indices=None, selected_cell_indices=None,
                     constrained_facets=None, constrained_edges=None,
                     smooth_constrained_edges=False, sizing_field=None, sizing_from_mesh=False):
    """等向重网格化已有体网格，返回 (顶点, 四面体, 材料编号)。

    输入为有限 Nx3 坐标及非空 Mx4 整数索引，要求无几何自交的共形
    流形四面体网格。允许混合绕序；输出单元统一正向。材料编号为
    长度 M 的正 int32 范围整数数组，默认全为 1。输出顶点及单元
    重新编号，材料编号随新单元传递，输入数组不改变。

    目标边长使用原坐标单位，并非硬上下界。默认严格保留外表面和
    材料界面三角面。设 remesh_boundaries=True 可重新划分这些曲面；
    同一界面上法向夹角至少 45° 的棱线保留为特征，允许沿棱线细分，
    共面网格边不锁定。曲面和体积可能近似变化；回到原坐标舍入后，
    如发生顶点重合、单元退化或翻转，则报错而非返回退化网格。
    fixed_vertex_indices 为可选的一维输入顶点行号。选定坐标不会被
    合并删除或由光顺移动，输出仍重新编号；重复行号按一个约束处理。
    None 和空序列均不添加固定点。

    selected_cell_indices 是非空输入单元行号序列，None 为全部。仅重划
    选区，允许重划边界时相邻单元可能随边界变化；冻结边界时未选单元
    原样保留。constrained_facets 和 constrained_edges 分别用输入顶点
    三元组和二元组标记实际输入面和边，顺序不限。冻结边界时约束原样
    保留，否则面和边允许原生分裂／折叠但不可翻转。允许边界重划时，
    smooth_constrained_edges=True 才沿约束折线移动可动点；固定角点不动。
    开启折线光顺不保证最小二面角改善。

    尺寸必须三选一：target_edge_length 单一长度；sizing_field(point,
    dimension, index) 回调，接受世界坐标三元组、原生维度及整数标记且
    返回有限正长度；或 sizing_from_mesh=True，从原始体网格采样原生尺寸
    场。尺寸场在任何重划开始前固定，回调会被原生算法同步反复调用。
    检查退化、连接关系及共用面同侧重叠，但不执行任意非相邻单元的
    相交检测，亦不隐式焊接或填洞。
    """
    from sindre_cgal import _tetrahedral_remeshing

    v = np.asarray(vertices, dtype=np.float64, order="C")
    t = np.asarray(tetrahedra)
    max_i32 = np.iinfo(np.int32).max
    if (v.ndim != 2 or v.shape[1] != 3 or len(v) < 4 or len(v) > max_i32
            or not np.isfinite(v).all()):
        raise ValueError("Expected finite Nx3 vertices with at least four rows")
    if (t.ndim != 2 or t.shape[1] != 4 or not len(t) or len(t) > max_i32
            or t.dtype.kind not in "iu"):
        raise ValueError("Expected nonempty Mx4 integer tetrahedra")
    if t.min() < 0 or t.max() >= len(v):
        raise ValueError("Tetrahedral vertex index out of range")
    material = np.ones(len(t), dtype=np.int32) if labels is None else np.asarray(labels)
    if (material.shape != (len(t),) or material.dtype.kind not in "iu"
            or material.min() < 1 or material.max() > max_i32):
        raise ValueError("Expected one positive int32 material label per tetrahedron")
    steps = index(iterations)
    if isinstance(iterations, (bool, np.bool_)) or not 1 <= steps <= max_i32:
        raise ValueError("Expected a positive int32 iteration count")
    for name, value in (("remesh_boundaries", remesh_boundaries),
                        ("smooth_constrained_edges", smooth_constrained_edges),
                        ("sizing_from_mesh", sizing_from_mesh)):
        if not isinstance(value, (bool, np.bool_)):
            raise TypeError(f"{name} must be a boolean")
    if (int(target_edge_length is not None) + int(sizing_field is not None) + int(sizing_from_mesh)) != 1:
        raise ValueError("Choose exactly one tetrahedral sizing mode")
    if sizing_field is not None and not callable(sizing_field):
        raise TypeError("sizing_field must be callable")
    length = 0.0 if target_edge_length is None else float(target_edge_length)
    if target_edge_length is not None and (not np.isfinite(length) or length <= 0):
        raise ValueError("Expected a finite positive target edge length")
    fixed = _constraint_indices(fixed_vertex_indices, len(v), "fixed vertex indices")
    selected = _constraint_indices(selected_cell_indices, len(t), "selected tetrahedral cell indices",
                                   require_nonempty=True)
    facets = _constraint_indices(constrained_facets, len(v), "constrained facet indices", width=3)
    edges = _constraint_indices(constrained_edges, len(v), "constrained edge indices", width=2)
    return _tetrahedral_remeshing.remesh(
        v, np.asarray(t, dtype=np.int32, order="C"),
        np.asarray(material, dtype=np.int32, order="C"), length, steps, bool(remesh_boundaries),
        fixed, selected, facets, edges, bool(smooth_constrained_edges), sizing_field, bool(sizing_from_mesh),
    )
