"""局部曲面微分性质。"""
from operator import index

import numpy as np


def fit_surface_jet(points, normal, *, degree=2, order=2, return_pca=False):
    """返回 (origin, frame, coefficients, condition_number)。

    points[0] 为估计位置，其余为局部三维邻域。normal 指定法向正侧。
    frame 的行依次为最大/最小主方向和法向；coefficients 起始两项为对应有符号主曲率，
    后续是 CGAL Monge 形式的三阶 4 项、四阶 5 项（按 order 返回）。
    拟合支持 1 <= degree <= 8，输出支持 1 <= order <= min(degree,4)。
    一阶不定义主方向，frame 前两行为正交切向基、coefficients 为空。
    return_pca=True 时追加三个降序原生 PCA 特征值和逐行特征向量，
    特征值还原为输入长度平方，不等同于 Monge 主曲率。退化或病态邻域报错。
    """
    from sindre_cgal import _surface_jet

    if not isinstance(return_pca,(bool,np.bool_)):
        raise TypeError("return_pca must be bool")
    if isinstance(degree,(bool,np.bool_)) or isinstance(order,(bool,np.bool_)):
        raise TypeError("degree and order must be integers")
    fit = _surface_jet.fit_with_pca if return_pca else _surface_jet.fit
    return fit(
        np.asarray(points, dtype=np.float64, order="C"),
        np.asarray(normal, dtype=np.float64),
        index(degree), index(order),
    )
