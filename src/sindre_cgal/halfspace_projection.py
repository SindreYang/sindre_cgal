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


def _halfspace_arrays_3(normals, offsets):
    normals, offsets = np.asarray(normals), np.asarray(offsets)
    if (normals.ndim != 2 or normals.shape[1] != 3 or offsets.ndim != 1
            or normals.shape[0] != offsets.size
            or normals.dtype.kind not in "fiu" or offsets.dtype.kind not in "fiu"):
        raise ValueError("Expected real (N,3) normals and (N,) offsets")
    return (np.asarray(normals, dtype=np.float64, order="C"),
            np.asarray(offsets, dtype=np.float64, order="C"))


def get_halfspace_interior_point(normals, offsets):
    """调用原生线性规划获取严格满足所有三维半空间的内部点。

    按行表示为 normals @ x <= offsets。只有在结果能表示为严格可行的
    float64 点时才返回；None 不代表交集为空，也可能是退化或 LP 无有限最优值。
    """
    from . import _halfspace_intersection_3

    return _halfspace_intersection_3.interior_point(*_halfspace_arrays_3(normals, offsets))


def get_halfspace_intersection(normals, offsets, *, interior=None, method="dual"):
    """计算有界且有体积的三维闭凸交集，返回顶点和朝外三角面。

    约束为 normals @ x <= offsets；可选 interior 必须严格满足全部约束。
    dual/explicit_dual 分别调用隐式和显式对偶的原生路径；都以输入
    float64 的实际二进制值精确构造。坐标再舍入为 float64，因而可能
    略微偏离原始平面；如果舍入破坏几何拓扑则报错。
    """
    from . import _halfspace_intersection_3

    normals, offsets = _halfspace_arrays_3(normals, offsets)
    if interior is None:
        point = np.empty((0, 3), dtype=np.float64)
    else:
        point = np.asarray(interior)
        if point.shape != (3,) or point.dtype.kind not in "fiu":
            raise ValueError("Expected a real three-dimensional interior point")
        point = np.asarray(point, dtype=np.float64).reshape(1, 3)
    return _halfspace_intersection_3.intersect(normals, offsets, point, method)
