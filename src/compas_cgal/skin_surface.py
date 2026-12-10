"""加权球诱导的三维 Skin Surface。"""
from operator import index

import numpy as np


def generate_skin_surface(
    centers, weights, *, shrink_factor=0.5, grow_balls=True, subdivisions=0, max_faces=300_000,
):
    """从 (N,3) 球心及 N 个正平方半径生成 Skin Surface。

    返回 (vertices, faces, components)，顶点为 float64、三角面为 int32；
    components 为逐面的从零开始的连通壳体编号。
    shrink_factor 在 [1e-8,1] 内，1 是 CGAL 原生球并集特例；
    小于 1 时 grow_balls=True 使用 CGAL 对输入权重除以收缩因子的构造，
    False 则保持输入权重并收缩球。subdivisions 指原生曲面细分轮数 (0–8)。
    面数超过 max_faces、输出非水密/非流形/自交或浮点退化时抛异常，
    不返回部分网格。基础混合复形先构造，故 max_faces 不是绝对内存上限。
    """
    from compas_cgal import _skin_surface

    xyz = np.asarray(centers, dtype=np.float64, order="C")
    w = np.asarray(weights, dtype=np.float64, order="C")
    if xyz.ndim != 2 or xyz.shape[1] != 3 or w.shape != (len(xyz),):
        raise ValueError("Expected (N,3) centers and (N,) squared radii")
    if not isinstance(grow_balls, (bool, np.bool_)):
        raise TypeError("grow_balls must be boolean")
    return _skin_surface.mesh(
        xyz, w, float(shrink_factor), bool(grow_balls), index(subdivisions), index(max_faces),
    )
