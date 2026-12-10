"""整数晶格单纯形的精确归一化体积。"""
import numpy as np


def get_lattice_simplex_volumes(simplices):
    """输入 (...,3,2) 三角形或 (...,4,3) 四面体，返回 Python 整数数组。

    返回 2×有向面积或 6×有向体积（均为边矩阵的精确行列式），零表示退化。
    输入只接受可无损表示为 int64 的整数数组，不截断浮点。输出 object
    数组的 dtype 用于保留超过 int64 的精确整数，形状是原输入的前导维。
    """
    from ._lattice_volumes import volumes

    src = np.asarray(simplices)
    if src.ndim < 2 or src.shape[-2:] not in ((3, 2), (4, 3)):
        raise ValueError("Expected (...,3,2) triangles or (...,4,3) tetrahedra")
    if src.dtype.kind not in "iu":
        raise TypeError("Expected integer lattice coordinates")
    if src.dtype.kind == "u" and src.size and src.max() > np.uint64(np.iinfo(np.int64).max):
        raise ValueError("Unsigned lattice coordinates exceed int64")
    d = src.shape[-1]
    packed = np.asarray(src, dtype=np.int64, order="C").reshape(-1, d * (d + 1))
    return np.asarray(volumes(packed, d), dtype=object).reshape(src.shape[:-2])
