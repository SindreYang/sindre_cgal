"""局部曲面微分性质。"""
from operator import index

import numpy as np


def fit_surface_jet(points, normal, *, degree=2, order=2):
    """返回 (origin, frame, coefficients, condition_number)。

    points[0] 为估计位置，其余为局部三维邻域。normal 指定法向正侧。
    frame 的行依次为最大/最小主方向和法向；coefficients 起始两项为对应有符号主曲率，
    后续是 CGAL Monge 形式的三阶 4 项、四阶 5 项（按 order 返回）。
    度数要求 2 <= order <= degree <= 4；退化或病态邻域拒绝拟合。
    """
    from sindre_cgal import _surface_jet

    return _surface_jet.fit(
        np.asarray(points, dtype=np.float64, order="C"),
        np.asarray(normal, dtype=np.float64),
        index(degree), index(order),
    )
