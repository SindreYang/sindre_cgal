"""Poincaré 单位圆盘的双曲 Delaunay 剖分。"""
import numpy as np


def get_hyperbolic_delaunay(points):
    """返回 (faces, edges, representatives)，均为 int32 原始点索引。

    points 是严格位于单位圆内的有限 (N,2) 坐标，不接受圆周上的理想点。
    faces 为 (F,3) 逆时针双曲三角形；edges 为 (E,2) 双曲测地线的端点，
    可能有不属于任何面的边，不包含无穷顶点，也不把测地线当作欧氏线段。
    重合点用最早出现的行号，representatives[i] 是第 i 个原始点的代表。
    当底层点集的欧氏仿射维数小于 2 时，沿用 CGAL 的空双曲面／边语义。
    双曲共圆时剖分不唯一，不保证输入重排前后选择同一条对角线。
    """
    from compas_cgal import _hyperbolic_triangulation

    p = np.asarray(points, dtype=np.float64, order="C")
    if p.ndim != 2 or p.shape[1] != 2:
        raise ValueError("Expected Poincare coordinates with shape (N, 2)")
    return _hyperbolic_triangulation.triangulate(p)
