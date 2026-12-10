"""四至六十四维的精确批量几何谓词（CGAL Kernel_d）。"""

from math import prod

import numpy as np


def _batch(points):
    """将任意前导批维折叠为一行一批的点坐标。"""
    p = np.asarray(points, dtype=np.float64, order="C")
    if p.ndim < 2 or not 4 <= p.shape[-1] <= 64:
        raise ValueError("Expected (...,N,D) points with dimension D in [4,64]")
    n, d = p.shape[-2:]
    batch = p.shape[:-2]
    return p.reshape(prod(batch), n*d), batch, n, d


def get_affine_rank(points):
    """返回 (...,N,D) 点批各自的仿射维数；空点集为 -1，单点为 0。"""
    from sindre_cgal import _kernel_d_predicates

    rows, batch, n, d = _batch(points)
    return _kernel_d_predicates.affine_rank(rows, n, d).reshape(batch)


def get_simplex_orientation(simplices):
    """返回 (...,D+1,D) 单纯形方向：-1、0、+1，0 表示仿射退化。"""
    from sindre_cgal import _kernel_d_predicates

    rows, batch, n, d = _batch(simplices)
    if n != d+1:
        raise ValueError("A full-dimensional simplex must have D+1 vertices")
    return _kernel_d_predicates.orientation(rows, d).reshape(batch)


def _query(simplices, queries, sphere):
    from sindre_cgal import _kernel_d_predicates

    rows, batch, n, d = _batch(simplices)
    q = np.asarray(queries, dtype=np.float64, order="C")
    if q.shape != (*batch, d):
        raise ValueError("Expected one query point per simplex")
    return _kernel_d_predicates.simplex_query(rows, q.reshape(prod(batch), d), n, sphere).reshape(batch)


def is_in_simplex(simplices, queries):
    """检测每个查询是否落在对应闭单纯形内，含边界。

    点集允许嵌入更高维空间，为 (...,N,D) 且 1 <= N <= D+1。
    单纯形顶点必须仿射无关；queries 为 (...,D)，结果为布尔数组。
    """
    return _query(simplices, queries, False).astype(bool)


def get_circumsphere_side(simplices, queries):
    """对满维非退化单纯形的外接球分类：外部 -1、球面 0、内部 +1。

    输入形状分别为 (...,D+1,D)、(...,D)。结果与各单纯形顶点绕序无关。
    """
    return _query(simplices, queries, True)


def compare_squared_distances(centers, left, right):
    """比较对应中心到左点、右点的平方距离，返回 -1、0、+1。

    输入均为形状相同的 (...,D)，不使用隐式广播；比较前不把精确距离
    转回 float64，因此极大或极小尺度不会让平方距离溢出或下溢。
    """
    from sindre_cgal import _kernel_d_predicates

    a, b, c = (np.asarray(x, dtype=np.float64, order="C") for x in (centers, left, right))
    if a.ndim < 1 or not 4 <= a.shape[-1] <= 64 or a.shape != b.shape or a.shape != c.shape:
        raise ValueError("Expected matching (...,D) coordinate arrays with D in [4,64]")
    return _kernel_d_predicates.compare_distances(
        a.reshape(-1, a.shape[-1]), b.reshape(-1, a.shape[-1]), c.reshape(-1, a.shape[-1]),
    ).reshape(a.shape[:-1])
