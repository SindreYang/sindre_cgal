"""二维/三维局部权重、三角区域面积，不要求构造网格或求解器。"""
import numpy as np

from sindre_cgal import _local_geometry_weights as _native


def _dispatch(points, method, methods, size, area):
    if method not in methods:
        raise ValueError("Unknown weight method")
    p = np.asarray(points, dtype=np.float64, order="C")
    if p.ndim < 2 or p.shape[-2] != size or p.shape[-1] not in (2, 3):
        raise ValueError(f"Expected (..., {size}, 2) or (..., {size}, 3) coordinates")
    d = p.shape[-1]
    return _native.evaluate(p.reshape(-1, size*d), d, methods[method], area).reshape(p.shape[:-2])


def get_local_weights(points, *, method="cotangent"):
    """批量计算原始局部权重，输入行序为 [p0, p1, p2, query]。

    p1 是被加权的相邻点，p0/p2 为共享边 (query, p1) 两侧的点。
    输入保持一致绕序，不做整环归一化。余切使用 CGAL 原公式
    2*(cot(beta)+cot(gamma))，不是已装配的 Laplace 矩阵系数。
    """
    methods = {"cotangent": 0, "authalic": 1, "discrete_harmonic": 2,
               "mean_value": 3, "tangent": 4, "wachspress": 5}
    return _dispatch(points, method, methods, 4, False)


def get_triangle_region_areas(triangles, *, method="barycentric"):
    """批量计算三角形贡献；重心与混合 Voronoi 面积归属于中间顶点。

    triangular 返回整三角面积，uniform 采用 CGAL 均匀权重，不是面积。
    """
    methods = {"triangular": 0, "barycentric": 1, "mixed_voronoi": 2, "uniform": 3}
    return _dispatch(triangles, method, methods, 3, True)
