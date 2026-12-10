"""使用 CGAL 精确二次规划投影到闭半空间交集。"""

from __future__ import annotations

import numpy as np


def project_points_to_halfspaces(points, normals, offsets):
    """把每个查询点正交投影到二维或三维闭凸区域。

    约束按原始行表示为 `normals @ x <= offsets`，法向不必单位化但
    不能为零。支持无界区域、相切约束和低维交集，不要求严格内部点。
    法向为 `(0, D)`、偏移为空时表示整个空间。空查询仍校验区域非空。

    返回 `(projected, distances, witness_offsets, witness_rows)`：
    投影坐标和欧氏距离为 float64，后两项为 int32。第 i 个查询的
    正乘子约束行为 `witness_rows[witness_offsets[i]:witness_offsets[i+1]]`；
    证书可能不唯一，冗余接触约束和零乘子约束不保证列出。

    输入以 float64 实际二进制值为准，CGAL 精确求解并核验可行性
    以及最优性。结果转回 float64 后可能略微偏离约束面（例如 1/3
    无法精确表示），距离和证书对应舍入前精确投影。不可表示的
    坐标/距离或舍入后无法区分的非零位移抛出 OverflowError。
    约束矛盾时抛出 ValueError，不返回近似解。
    """
    from sindre_cgal import _halfspace_projection

    def array(value, ndim):
        raw = np.asarray(value)
        if raw.ndim != ndim:
            raise ValueError("Expected (N,D) points, (M,D) normals and (M,) offsets")
        if raw.dtype.kind not in "fiu":
            raise ValueError("Expected real numeric arrays")
        return np.asarray(raw, dtype=np.float64, order="C")

    return _halfspace_projection.project(array(points, 2), array(normals, 2), array(offsets, 1))
