"""CGAL 四面体体网格处理。"""

from operator import index

import numpy as np


def remesh_tetrahedra(vertices, tetrahedra, target_edge_length, *,
                     labels=None, iterations=1, remesh_boundaries=False):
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
    检查退化、连接关系及共用面同侧重叠，但不执行任意非相邻单元的
    相交检测，亦不隐式焊接或填洞。
    """
    from compas_cgal import _tetrahedral_remeshing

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
    length = float(target_edge_length)
    if not np.isfinite(length) or length <= 0:
        raise ValueError("Expected a finite positive target edge length")
    if not isinstance(remesh_boundaries, (bool, np.bool_)):
        raise TypeError("remesh_boundaries must be a boolean")
    return _tetrahedral_remeshing.remesh(
        v, np.asarray(t, dtype=np.int32, order="C"),
        np.asarray(material, dtype=np.int32, order="C"), length, steps, bool(remesh_boundaries),
    )
