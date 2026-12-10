"""二维直线和三维平面的精确重合去重键。"""
import numpy as np


def get_hyperplane_keys(coefficients, *, oriented=False):
    """将 Nx3 / Nx4 的隐式直线/平面系数化为本原大整数系数。

    首两/三列是法向，最后一列是常数项。相同超平面在精确二进有理语义
    下有相同的键，不使用 epsilon 或单位化舍入。若 oriented=True 则保留
    法向的符号（区分相反半空间）。返回与输入同形的 Python 大整数数组。
    """
    from ._canonical_hyperplanes import normalize

    if not isinstance(oriented, (bool, np.bool_)):
        raise TypeError("oriented must be boolean")
    source = np.asarray(coefficients)
    if source.ndim != 2 or source.shape[1] not in (3, 4):
        raise ValueError("Expected Nx3 lines or Nx4 planes")
    if source.dtype.kind not in "iuf":
        raise TypeError("Expected real coefficients")
    rows = np.asarray(source, dtype=np.float64, order="C")
    if source.dtype.kind in "iu" and not np.all(source.astype(object) == rows.astype(object)):
        raise ValueError("These integer coefficients are not exactly representable as float64")
    if source.dtype.kind == "f" and source.dtype.itemsize > 8 and np.any(source != rows):
        raise ValueError("These coefficients lose precision as float64")
    return np.asarray(normalize(rows, bool(oriented)), dtype=object).reshape(rows.shape)
