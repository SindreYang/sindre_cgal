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


def _kernel_rows(points):
    rows=np.asarray(points,dtype=np.float64,order="C")
    if rows.ndim!=2 or not 1<=rows.shape[1]<=64:
        raise ValueError("Expected one (N,D) coordinate array with 1 <= D <= 64")
    return rows


def _points_same_shape(left, right):
    a=_kernel_rows(left)
    b=_kernel_rows(right)
    if a.shape!=b.shape:
        raise ValueError("Expected matching coordinate arrays")
    return a,b


def compare_lexicographic_points(left, right):
    """逐行以原生精确字典序比较，返回 -1/0/1。"""
    from sindre_cgal import _kernel_d_constructions

    return _kernel_d_constructions.compare_lex(*_points_same_shape(left,right))


def get_squared_distances(left, right):
    """逐行计算各维均参与的平方距离，转换为 float64。"""
    from sindre_cgal import _kernel_d_constructions

    return _kernel_d_constructions.squared_distance(*_points_same_shape(left,right))


def get_oriented_circumsphere_side(simplex, queries):
    """返回定向外接球侧；交换两个定义点会翻转符号。"""
    from sindre_cgal import _kernel_d_constructions

    return _kernel_d_constructions.oriented_side(_kernel_rows(simplex),_kernel_rows(queries))


def get_sphere_center(simplex):
    """计算 d+1 个仿射无关点定义的外接球中心。"""
    from sindre_cgal import _kernel_d_constructions

    return _kernel_d_constructions.sphere_center(_kernel_rows(simplex))


def get_hyperplane_side(coefficients, queries):
    """对 d+1 个系数定义的超平面返回 -1/0/1。"""
    from sindre_cgal import _kernel_d_constructions

    return _kernel_d_constructions.plane_side(np.asarray(coefficients,dtype=np.float64).reshape(1,-1),_kernel_rows(queries))


def affine_transform_points(points, matrix):
    """用原生仿射变换对象作用于点，拒绝透视矩阵。"""
    from sindre_cgal import _kernel_d_constructions

    return _kernel_d_constructions.affine(_kernel_rows(points),np.asarray(matrix,dtype=np.float64))


def _linear_object(item):
    name,payload=item
    modes=("line","ray","segment","hyperplane")
    if name not in modes:
        raise ValueError("Expected line, ray, segment or hyperplane")
    rows=np.asarray(payload,dtype=np.float64)
    if name=="hyperplane" and rows.ndim==1:
        rows=rows.reshape(1,-1)
    return rows,modes.index(name)


def do_intersect_linear_objects(left, right):
    """原生判断线、射线、线段或其与超平面的相交。两个超平面不支持。"""
    from sindre_cgal import _kernel_d_constructions

    return _kernel_d_constructions.intersects(*_linear_object(left),*_linear_object(right))


def get_linear_object_intersection(left, right):
    """返回 None 或 (point/line/ray/segment, points)，无界对象不会被截断。"""
    from sindre_cgal import _kernel_d_constructions

    kind,points=_kernel_d_constructions.intersection(*_linear_object(left),*_linear_object(right))
    return None if kind==-1 else (("point","line","ray","segment")[kind],points)
