import numpy as np
from compas.geometry import Point
from compas.plugins import plugin

from sindre_cgal import _triangulation  # type: ignore
from sindre_cgal import _types_std  # type: ignore
from sindre_cgal.types import FacesNumpy
from sindre_cgal.types import VerticesFacesNumpy


@plugin(category="triangulation", requires=["sindre_cgal"])
def delaunay_triangulation(points: list[Point]) -> FacesNumpy:
    """Construct a Delaunay triangulation from a set of points.

    Parameters
    ----------
    points
        Points of the triangulation.

    Returns
    -------
    FacesNumpy
        The faces of the triangulation.

    Examples
    --------
    >>> from compas.geometry import Pointcloud
    >>> from compas.datastructures import Mesh
    >>> from sindre_cgal.triangulation import delaunay_triangulation

    >>> points = Pointcloud.from_bounds(8, 5, 0, 17)
    >>> triangles = delaunay_triangulation(points)

    >>> mesh = Mesh.from_vertices_and_faces(points, triangles)

    """
    vertices = np.asarray(points, dtype=np.float64, order="C")
    return _triangulation.delaunay_triangulation(vertices)


def _constraint_arrays(boundary, points, holes, curves):
    """统一可选空矩阵和 NumPy 输入，不使用数组真值判断。"""
    boundary = np.asarray(boundary, dtype=np.float64, order="C")
    points = np.empty((0, 2)) if points is None else np.asarray(points, dtype=np.float64, order="C")
    if points.ndim == 1 and not points.size:
        points = points.reshape(0, 2)
    holes_vector = _types_std.VectorRowMatrixXd()
    for ring in () if holes is None else holes:
        holes_vector.append(np.asarray(ring, dtype=np.float64, order="C"))
    curves_vector = _types_std.VectorRowMatrixXd()
    for line in () if curves is None else curves:
        curves_vector.append(np.asarray(line, dtype=np.float64, order="C"))
    return boundary, points, holes_vector, curves_vector


def _constrained_triangulation(boundary, points, holes, curves, conforming, *, gabriel=False):
    boundary, points, holes_vector, curves_vector = _constraint_arrays(boundary, points, holes, curves)
    return _triangulation.constrained_delaunay_triangulation(
        boundary, points, holes_vector, curves_vector, conforming, is_gabriel=gabriel
    )


@plugin(category="triangulation", requires=["sindre_cgal"])
def constrained_delaunay_triangulation(
    boundary: list[Point], points=None, holes=None, curves=None
) -> VerticesFacesNumpy:
    """约束 Delaunay 三角剖分，自动精确拆分相交线约束。

    boundary 和 holes 是外环和孔环。各孔须严格位于外环内部，
    且不得触边、相交或互相嵌套。curves 仅约束网格边，即使闭合也
    不会挖孔。可用 NumPy 二维点数组或列表；读取 XY，输出 Z 为零。
    点和曲线可省略。计算为精确几何，顶点以 float64 输出。
    """
    return _constrained_triangulation(boundary, points, holes, curves, False)


@plugin(category="triangulation", requires=["sindre_cgal"])
def conforming_delaunay_triangulation(
    boundary, points=None, holes=None, curves=None, *, criterion: str = "delaunay"
) -> VerticesFacesNumpy:
    """保留外边界、孔环与普通线约束，必要时拆分约束边。

    criterion 默认为 "delaunay"，保留以往结果。传入 "gabriel" 时，
    采用 CGAL 原生 Gabriel 细分：每段约束边的开直径圆内没有其他顶点，
    因此相同输入可能得到更多顶点。两种模式都读取 XY，输出顶点的 Z 为零。
    """
    if not isinstance(criterion, str) or criterion not in ("delaunay", "gabriel"):
        raise ValueError("criterion must be 'delaunay' or 'gabriel'")
    return _constrained_triangulation(boundary, points, holes, curves, True, gabriel=criterion == "gabriel")


def refined_delaunay_mesh(
    boundary,
    points=None,
    holes=None,
    curves=None,
    maxlength=None,
    is_optimized=False,
    *,
    min_angle: float | None = None,
) -> VerticesFacesNumpy:
    """Construct a refined Delaunay mesh.

    Parameters
    ----------
    boundary : :class:`compas.geometry.Polygon`
        The boundary of the triangulation.
    points : list[:class:`compas.geometry.Point`], optional
        Additional internal points.
    holes : list[:class:`compas.geometry.Polygon`], optional
        Internal boundary polygons strictly inside the outer ring and mutually disjoint.
    curves : list[:class:`compas.geometry.Polyline`], optional
        Internal constraint curves.
    maxlength : float, optional
        The maximum length of the triangle edges.
    is_optimized : bool, optional
        Apply LLoyd's optimisation [1]_.
    min_angle : float, optional
        Minimum-angle refinement criterion in degrees, from 0 to 20.7.
        Zero disables the shape criterion. None preserves the previous default:
        CGAL's default shape criterion without maxlength, size-only otherwise.
        Sharp input constraints can still prevent the requested angle locally.

    Returns
    -------
    :attr:`sindre_cgal.types.VerticesFacesNumpy`

    References
    ----------
    .. [1] https://doc.cgal.org/latest/Mesh_2/index.html#secMesh_2_meshes

    """
    boundary, points, holes_vector, curves_vector = _constraint_arrays(boundary, points, holes, curves)

    maxlength = 0.0 if maxlength is None else float(maxlength)
    min_angle = None if min_angle is None else float(min_angle)

    # Call C++ function with proper type conversion and parameter order
    return _triangulation.refined_delaunay_mesh(
        boundary,  # B: numpy array (Nx2)
        points,  # P: numpy array (Mx2)
        holes_vector,  # holes: VectorRowMatrixXd
        curves_vector,  # curves: VectorRowMatrixXd
        min_angle,  # shape criterion in degrees, or None for legacy default
        maxlength,  # maxlength: float
        is_optimized,  # is_optimized: bool
    )
