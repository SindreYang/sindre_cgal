"""在不展开笛卡尔积的情况下搜索排序轴的配对和。"""
import numpy as np


def get_pair_sum_lower_bound(left, right, threshold):
    """返回不小于阈值的最小 a[i]+b[j] 及原始索引 (sum, i, j)。

    输入为各自非降的有限一维数组。数值按 float64 的精确二进有理值比较，
    和仅在输出时转换回 float64，并列时返回字典序最小索引。
    若不存在合适配对，或任一轴为空，返回 None；溢出报告异常。
    """
    from ._sorted_pair_sums import lower_bound_sum

    a, b = (np.asarray(x, dtype=np.float64, order="C") for x in (left, right))
    if a.ndim != 1 or b.ndim != 1:
        raise ValueError("Expected one-dimensional axes")
    value, i, j = lower_bound_sum(a, b, float(threshold))
    return None if i < 0 else (value, i, j)
