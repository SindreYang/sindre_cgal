"""CGAL 一元多项式的精确实根隔离。"""

import numpy as np


def get_real_root_intervals(coefficients):
    """返回按实根严格升序排列的 (bounds, multiplicities)。

    coefficients 为有限一维坐标，按常数项到最高次项排列；float64 的
    输入值按其精确二进制有理数解释。忽略末尾零系数，实际次数最多 256。
    非零常数返回空数组；零多项式有无限多根，抛 ValueError。

    bounds 为 (K,2) float64 保守闭区间；可精确表示的根对应单点，
    否则采用夹住根的两相邻可表示值。根超出 float64 范围时使用一侧
    无穷端点。不同精确根的浮点包围区间可能相接甚至相同，但不会合并。
    multiplicities 为 (K,) int32 重数，同一区间值的行不等于同一个根。
    """
    from compas_cgal import _algebraic_roots

    c = np.asarray(coefficients, dtype=np.float64, order="C")
    if c.ndim != 1:
        raise ValueError("Expected one-dimensional polynomial coefficients")
    return _algebraic_roots.isolate(c)
