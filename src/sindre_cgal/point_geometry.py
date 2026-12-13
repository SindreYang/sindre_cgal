# 点集的凸包与三维剖分；返回原始点数组中的索引。
import numpy as np

from sindre_cgal import _point_geometry  # type: ignore


def convex_hull_indices(points):
    """返回点集凸包，不复制顶点，支持二维和三维坐标。

    二维返回逆时针顶点索引（不重复首点），共线时仅返回端点。
    三维返回三角面索引，要求输入张成一个体积。
    重复坐标保留首次出现的索引。
    """
    coords = np.asarray(points, dtype=np.float64, order="C")
    if coords.ndim != 2 or coords.shape[1] not in (2, 3):
        raise ValueError("Expected an Nx2 or Nx3 point array")
    if coords.shape[1] == 2:
        return _point_geometry.hull2(coords).reshape(-1)
    return _point_geometry.hull3(coords)


def coplanar_hull_indices(points):
    """返回三维共面点集的开口凸包三角面。

    输入为有限的 Nx3 坐标，去重后必须精确共面且不共线。
    返回形状为 (面数, 3) 的 int32 索引；重合坐标保留输入首次出现的行号。
    同一网格的面绕序一致，但不承诺法线朝向、面顺序或固定对角线。
    结果是单层开口曲面，没有体积，不会生成相反方向的第二层。
    """
    coords = np.asarray(points, dtype=np.float64, order="C")
    if coords.ndim != 2 or coords.shape[1] != 3:
        raise ValueError("Expected an Nx3 point array")
    return _point_geometry.coplanar_hull3(coords)


def tetrahedralize_points(points, *, weights=None):
    """返回原始点索引构成的正向四面体，仅用于无边界约束的点集。

    不提供权重时使用三维 Delaunay；提供权重时使用正则剖分
    （power distance）。隐藏站点不出现在输出中，同坐标保留
    最大权重的站点，权重相同则保留最先出现的站点。
    """
    coords = np.asarray(points, dtype=np.float64, order="C")
    if coords.ndim != 2 or coords.shape[1] != 3:
        raise ValueError("Expected an Nx3 point array")
    if weights is None:
        return _point_geometry.delaunay3(coords)
    w = np.asarray(weights, dtype=np.float64, order="C")
    if w.ndim != 1 or len(w) != len(coords):
        raise ValueError("Expected one weight per point")
    return _point_geometry.regular3(coords, w[:, None])


def get_spherical_delaunay(points, *, center=(0, 0, 0), radius=1.0):
    """将三维输入沿径向投到指定球面，返回 (投影点, 实面, 补拓扑面)。

    两组 Nx3 面索引都直接引用输入行号，补拓扑面不应作为实际表面使用。
    超近径向方向、中心点和不能形成二维球面剖分的输入会抛异常。
    """
    from sindre_cgal import _spherical_triangulation

    c = np.asarray(center, dtype=np.float64)
    if c.shape != (3,):
        raise ValueError("Expected a center with three coordinates")
    return _spherical_triangulation.triangulate(
        np.asarray(points, dtype=np.float64, order="C"),
        c.reshape(1, 3),
        radius,
    )


def get_periodic_delaunay(points, *, period=1.0, origin=None):
    """正方形或立方体周期域上的 Delaunay，返回 (原行号, 每角整数偏移)。

    输入位于半开域 [origin, origin+period)，不自动回绕，也不接受重合点。
    二维结果为三角形，三维为四面体；将偏移乘 period 加到对应原始点，
    得到一个展开的单纯形。周期等价的重复单纯形不输出。
    """
    coords = np.asarray(points, dtype=np.float64, order="C")
    if coords.ndim != 2 or coords.shape[1] not in (2, 3):
        raise ValueError("Expected Nx2 or Nx3 points")
    dim = coords.shape[1]
    offset = np.zeros(dim) if origin is None else np.asarray(origin, dtype=np.float64)
    if offset.shape != (dim,):
        raise ValueError("Expected origin with matching dimension")
    if dim == 2:
        from sindre_cgal import _periodic_delaunay_2 as native
    else:
        from sindre_cgal import _periodic_delaunay_3 as native
    simplices, offsets = native.triangulate(coords, offset.reshape(1, dim), period)
    return simplices, offsets.reshape(-1, dim + 1, dim)
