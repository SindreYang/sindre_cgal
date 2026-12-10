"""CGAL 一元多项式的精确实根隔离。"""

import numpy as np


def get_real_root_intervals(coefficients):
    """返回按实根严格升序排列的 (bounds, multiplicities)。

    coefficients 为有限的一维整数或实浮点系数，按常数项到最高次项排列；
    转为 float64 后按其精确二进制有理数解释。不接受复数 dtype，即使
    虚部为零。忽略末尾零系数，实际次数最多 256。
    非零常数返回空数组；零多项式有无限多根，抛 ValueError。

    bounds 为 (K,2) float64 保守闭区间；可精确表示的根对应单点，
    否则采用夹住根的两相邻可表示值。根超出 float64 范围时使用一侧
    无穷端点。不同精确根的浮点包围区间可能相接甚至相同，但不会合并。
    multiplicities 为 (K,) int32 重数，同一区间值的行不等于同一个根。
    """
    from sindre_cgal import _algebraic_roots

    raw = np.asarray(coefficients)
    if raw.ndim != 1:
        raise ValueError("Expected one-dimensional polynomial coefficients")
    if raw.dtype.kind not in "iuf":
        raise ValueError("Expected real numeric polynomial coefficients")
    c = np.require(raw, dtype=np.float64, requirements=("C", "A"))
    return _algebraic_roots.isolate(c)
