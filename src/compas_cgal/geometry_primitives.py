"""NumPy 几何谓词、包围体和拟合，无须构造网格容器。"""
import numpy as np

from compas_cgal import _geometry_primitives as _native


def _array(x):
    return np.asarray(x, dtype=np.float64, order="C")


def _simplex(simplex):
    x = _array(simplex)
    if x.ndim < 2 or x.shape[-1] not in (2, 3) or x.shape[-2] != x.shape[-1] + 1:
        raise ValueError("Expected (...,3,2) triangles or (...,4,3) tetrahedra")
    return x


def get_orientation(simplex):
    """返回二维或三维单纯形的方向 -1、0、+1，支持任意前导批维。"""
    x = _simplex(simplex)
    d = x.shape[-1]
    return _native.predicate(x.reshape(-1, d*(d+1)), d, False).reshape(x.shape[:-2])


def get_circumball_side(simplex, query):
    """外接圆或球的内部 +1、边界 0、外部 -1；与顶点绕序无关。"""
    x = _simplex(simplex)
    d = x.shape[-1]
    q = _array(query)
    if q.shape != (*x.shape[:-2], d):
        raise ValueError("One query is required for each simplex")
    packed = np.concatenate((x, q[..., None, :]), axis=-2).reshape(-1, d*(d+2))
    return _native.predicate(packed, d, True).reshape(x.shape[:-2])


def get_min_enclosing_ball(points):
    """返回最小包围圆/球的 (center, radius)；允许重复点，不允许空输入。

    二维中心精确构造后转 float64；三维为浮点优化。均复查输出包围半径。
    """
    x = _array(points)
    if x.ndim != 2 or x.shape[1] not in (2, 3):
        raise ValueError("Expected Nx2 or Nx3 points")
    return _native.circle(x) if x.shape[1] == 2 else _native.sphere(x)


def get_min_bounding_rectangle(points):
    """返回最小面积矩形的四个有序边界角点；要求非共线二维坐标。"""
    return _native.rectangle(_array(points))


def fit_pointset_line(points):
    """三维点拟合直线，返回 (centroid, unit_direction, fit_quality)。"""
    return _native.fit(_array(points), False)


def fit_pointset_plane(points):
    """三维点拟合平面，返回 (centroid, unit_normal, fit_quality)。"""
    return _native.fit(_array(points), True)


def get_oriented_bounding_box(points):
    """为非共面三维点返回接近最小体积的八个有序包围盒角点。

    CGAL 的优化不保证全局最优。角点 0、1、2、3 是同一面；
    对侧对应角点依次为 5、6、7、4，沿用 CGAL make_hexahedron 顺序。
    退化点集或浮点精度不足以保持正交、包含时抛异常。
    """
    from compas_cgal import _oriented_box

    return _oriented_box.get_box(_array(points))


def get_convex_hull_distance(left, right):
    """计算两点集凸包的最短距离，返回 (平方距离, 左右见证点, 左右支撑行号)。

    支撑行号各对应一个输入数组。允许低秩，凸包相交时距离为零。
    维数只须匹配，不限二维或三维；内部精确求解，输出转 float64。
    """
    from compas_cgal import _convex_distance

    return _convex_distance.distance(_array(left), _array(right))
