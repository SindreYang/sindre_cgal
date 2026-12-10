"""二维单模铸造的无旋转平移脱模查询。"""

import numpy as np


def _xy(values):
    """转换轮廓或方向到二维坐标数组。"""
    a = np.asarray(values, dtype=np.float64, order="C")
    if a.ndim != 2 or a.shape[1] != 2:
        raise ValueError("Expected (N,2) coordinates")
    return a


def get_mold_pullout_edges(polygon, directions):
    """返回每个平移方向的脱模出口边原始编号，不能脱模时为 -1。

    polygon 为单个无孔简单多边形 (N,2)，允许任意绕序、可重复首点闭环，
    不允许连续三顶点共线。编号 i 表示顶点 i 到下一顶点的边，包含首尾边。
    directions 为非零方向向量 (M,2)，不必归一化。允许贴着型腔边滑动，
    但不允许穿过型腔壁。不是两独立多边形的碰撞或运动规划查询。
    """
    from sindre_cgal import _planar_mold_casting

    return _planar_mold_casting.query(_xy(polygon), _xy(directions))


def get_mold_pullout_ranges(polygon):
    """返回 (top_edges, boundary_directions, boundary_refs)。

    top_edges 是可作为脱模出口的原始边编号。其余两数组均为 (K,2,2)，
    第二维从起始方向顺时针到终止方向，闭区间含两端；端点相同即单一方向。
    boundary_directions 为 float64 方向（按最大绝对分量缩放，可能有舍入）。
    boundary_refs 的每个端点存 (原边号, ±1)，沿该边或逆该边表示精确方向。
    如需避免浮点方向舍入影响，请使用原始顶点与这个有向边引用。
    """
    from sindre_cgal import _planar_mold_casting

    ids, vectors, refs = _planar_mold_casting.ranges(_xy(polygon))
    return ids, vectors.reshape(len(ids), 2, 2), refs.reshape(len(ids), 2, 2)
