"""NumPy 几何谓词、包围体和拟合，无须构造网格容器。"""
import numpy as np

from sindre_cgal import _geometry_primitives as _native
from sindre_cgal._bounding_api import get_approximate_nd_ellipsoid as get_approximate_nd_ellipsoid
from sindre_cgal._bounding_api import get_exact_nd_enclosing_annulus as get_exact_nd_enclosing_annulus
from sindre_cgal._bounding_api import get_exact_nd_enclosing_sphere as get_exact_nd_enclosing_sphere
from sindre_cgal._bounding_api import get_minimum_enclosing_ball_of_balls as get_minimum_enclosing_ball_of_balls
from sindre_cgal._bounding_api import get_minimum_enclosing_ball_with_support as get_minimum_enclosing_ball_with_support
from sindre_cgal._bounding_api import get_minimum_enclosing_ellipse as get_minimum_enclosing_ellipse
from sindre_cgal._bounding_api import get_minimum_enclosing_parallelogram as get_minimum_enclosing_parallelogram
from sindre_cgal._bounding_api import get_minimum_enclosing_strip as get_minimum_enclosing_strip
from sindre_cgal._bounding_api import get_rectangular_p_centers as get_rectangular_p_centers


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
    from sindre_cgal import _oriented_box

    return _oriented_box.get_box(_array(points))


def get_convex_hull_distance(left, right):
    """计算两点集凸包的最短距离，返回 (平方距离, 左右见证点, 左右支撑行号)。

    支撑行号各对应一个输入数组。允许低秩，凸包相交时距离为零。
    维数只须匹配，不限二维或三维；内部精确求解，输出转 float64。
    """
    from sindre_cgal import _convex_distance

    return _convex_distance.distance(_array(left), _array(right))


def get_oriented_circumball_side(simplex, query):
    """返回带绕向的二维外接圆或三维外接球侧，-1/0/1。

    三角形或四面体交换两个定义点会翻转符号；不同于不受绕向影响的
    get_circumball_side。query 可为一个点或按行给出的多个点。
    """
    from sindre_cgal import _kernel_exact_modes

    row=_array(query)
    basis=_simplex(simplex)
    if basis.ndim!=2 or row.ndim not in (1,2):
        raise ValueError("Expected one oriented simplex and one or more row-wise query points")
    out=_kernel_exact_modes.oriented_circumball(basis,np.atleast_2d(row))
    return int(out[0]) if row.ndim==1 else out


def get_rational_rotation_2(direction, *, epsilon=1e-8, exact=False):
    """由二维方向和误差上界构造原生有理旋转。

    默认返回 2×2 浮点矩阵。exact=True 时也返回四个行优先的精确分数字符串，
    可用 fractions.Fraction 读取。方向不需要预先归一化。
    """
    from sindre_cgal import _kernel_exact_modes

    xy=_array(direction)
    if xy.shape!=(2,):
        raise ValueError("Expected a two-component direction")
    out,coefficients=_kernel_exact_modes.rational_rotation(float(xy[0]),float(xy[1]),float(epsilon))
    return (out,coefficients) if exact else out


def _geometry_measure(items, kind, measure):
    kinds=("points","segments","triangles","tetrahedra")
    if kind not in kinds:
        raise ValueError("Expected points, segments, triangles or tetrahedra")
    k=kinds.index(kind)
    a=_array(items)
    if (k==0 and (a.ndim!=2 or a.shape[1]!=3)) or (k and (a.ndim!=3 or a.shape[1:]!=(k+1,3))):
        raise ValueError("Expected (N,3) points or (N,K,3) primitive coordinates")
    if measure is None:
        measure=k
    if isinstance(measure,(bool,np.bool_)) or not isinstance(measure,(int,np.integer)) or not 0<=measure<=k:
        raise ValueError("measure must be an integer between 0 and the primitive dimension")
    return a.reshape(len(a),3*(k+1)),k,int(measure)


def fit_geometry_line(items, *, kind="points", measure=None):
    """按图元测度拟合，返回 (质心, 单位方向, 拟合质量)。

    measure=0/1/2/3 对应点数/长度/面积/体积，默认使用图元自身的维数。
    """
    from sindre_cgal import _measured_geometry

    return _measured_geometry.fit(*_geometry_measure(items,kind,measure),False)


def fit_geometry_plane(items, *, kind="points", measure=None):
    """按图元测度拟合平面，返回 (质心, 单位法线, 拟合质量)。"""
    from sindre_cgal import _measured_geometry

    return _measured_geometry.fit(*_geometry_measure(items,kind,measure),True)


def get_geometry_centroid(items, *, kind="points", measure=None):
    """返回同一组 3D 图元按点数、长度、面积或体积积分得到的原生质心。"""
    from sindre_cgal import _measured_geometry

    return _measured_geometry.centroid(*_geometry_measure(items,kind,measure))


def get_geometry_barycenter(points, weights):
    """对三维点计算原生带权重心。权重和不能为零。"""
    from sindre_cgal import _measured_geometry

    values=_array(weights)
    if values.ndim!=1:
        raise ValueError("Expected one weight per point")
    return _measured_geometry.barycenter(_array(points),values)
