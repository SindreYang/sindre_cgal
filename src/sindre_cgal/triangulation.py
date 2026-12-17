from typing import NamedTuple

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


class PlanarInsertionConflicts(NamedTuple):
    """假设插点的原生冲突面、边界边及将被隐藏的原编号。-1 代表无穷顶点。"""

    faces: np.ndarray
    boundary: np.ndarray
    hidden_vertices: np.ndarray


class PlanarPowerDual(NamedTuple):
    """精确功率图的有限顶点与原生线段/射线/直线。"""

    face_sites: np.ndarray
    vertices: np.ndarray
    edge_sites: np.ndarray
    edge_kinds: np.ndarray
    edge_geometry: np.ndarray


def _single_planar_point(point):
    coord = np.asarray(point, dtype=np.float64, order="C")
    if coord.shape != (2,):
        raise ValueError("Expected one 2D point")
    return coord.reshape(1, 2)


class PlanarDelaunay2:
    """可复用二维精确 Delaunay 定位，不改变坐标和原行号。"""

    def __init__(self, points):
        from sindre_cgal import _planar_triangulation_modes

        self._state = _planar_triangulation_modes.PlanarDelaunay2(
            np.asarray(points, dtype=np.float64, order="C"),
        )

    def locate(self, queries):
        """返回 (Q,4) 行 (类型, 三个原站点索引)，未使用索引为 -1。

        类型 0/1/2 分别为顶点、边、面；3 为凸包外，4 为仿射包外。
        支持空/低维点集但不接受重复坐标。
        """
        return self._state.locate(np.asarray(queries, dtype=np.float64, order="C"))


    def get_conflicts(self, point):
        """假设插入一个点，返回原生冲突面和边界，不修改剖分。"""
        return PlanarInsertionConflicts(*self._state.get_conflicts(_single_planar_point(point)))


class RegularTriangulation2:
    """原生精确二维正则剖分；权重和功率距离均为坐标单位的平方。"""

    def __init__(self, points, weights):
        from sindre_cgal import _planar_triangulation_modes

        w = np.asarray(weights, dtype=np.float64, order="C")
        if w.ndim != 1:
            raise ValueError("Expected weights with shape (N,)")
        self._state = _planar_triangulation_modes.RegularTriangulation2(
            np.asarray(points, dtype=np.float64, order="C"), w,
        )

    def get_geometry(self):
        """返回 (三角面原站点编号, 所有可见站点编号)，低维无面。"""
        return self._state.get_geometry()

    def get_hidden_sites(self):
        """列出参与原生剖分但没有可见功率单元的原站点编号。"""
        return self._state.get_hidden_sites()

    def get_nearest_power_sites(self, queries):
        """返回 (原站点编号, 平方距离减权重)；平局择一，空集 -1/NaN。"""
        return self._state.get_nearest_power_sites(np.asarray(queries, dtype=np.float64, order="C"))


    def get_conflicts(self, point, *, weight=0.0):
        """假设插入加权点，返回冲突面、边界及会隐藏的顶点，不修改剖分。"""
        return PlanarInsertionConflicts(*self._state.get_conflicts(_single_planar_point(point), float(weight)))

    def get_voronoi_topology(self):
        """把当前原生正则剖分直接交给 CGAL 功率 Voronoi 适配器。"""
        from sindre_cgal.voronoi_2 import VoronoiTopology2

        return VoronoiTopology2(*self._state.get_voronoi_topology())

    def get_power_dual(self):
        """返回功率中心和未裁剪的原生对偶边。

        每条 edge_geometry 为四列：0 类线段为两个端点，1 类射线和
        2 类直线为 (原点, 保持方向的非单位向量)。下标指原加权站点。
        """
        return PlanarPowerDual(*self._state.get_power_dual())


class CDTConstraintHierarchy(NamedTuple):
    """精确 CDT 的原始约束链和各子约束的源上下文。"""

    vertices: np.ndarray
    source_offsets: np.ndarray
    source_vertices: np.ndarray
    subedges: np.ndarray
    context_offsets: np.ndarray
    contexts: np.ndarray


def get_cdt_constraint_hierarchy(boundary, points=None, holes=None, curves=None):
    """按外环、孔、普通曲线的用户顺序返回实际 CDT 约束链。

    原始约束每一行的子顶点链由 source_offsets 切分，闭合环保留闭合点。
    subedges 每行是一个无向子约束的顶点索引；对应 contexts 每行是
    (原始约束索引, 相对当前子约束方向的 +1 / -1)，保留重叠来源。
    """
    from sindre_cgal import _planar_triangulation_modes

    return CDTConstraintHierarchy(*_planar_triangulation_modes.get_cdt_constraint_hierarchy(
        *_constraint_arrays(boundary, points, holes, curves),
    ))


class _PlanarMeshingSteps2:
    def is_done(self):
        """检查原生待处理队列是否结束。"""
        return self._state.is_done()

    def step(self, count=1):
        """至多推进 count 个原生操作，返回是否完成，不保证每步插点。"""
        if (not isinstance(count, (int, np.integer)) or isinstance(count, (bool, np.bool_))
                or not 0 < count <= np.iinfo(np.int32).max):
            raise ValueError("count must be a positive int32")
        return self._state.step(int(count))

    def get_mesh(self):
        """返回当前独立网格快照 (XYZ 顶点, 域内三角面)，Z 为零。"""
        return self._state.get_mesh()


class PlanarConformingMesher2(_PlanarMeshingSteps2):
    """逐步运行原生约束一致 Delaunay 或 Gabriel 细化，仅拆需要的约束边。"""

    def __init__(self, boundary, points=None, holes=None, curves=None, *, criterion="delaunay"):
        from sindre_cgal import _planar_meshing_steps

        if criterion not in ("delaunay", "gabriel"):
            raise ValueError("criterion must be 'delaunay' or 'gabriel'")
        self._state = _planar_meshing_steps.PlanarConformingMesher2(
            *_constraint_arrays(boundary, points, holes, curves), criterion == "gabriel",
        )

    def get_criteria_status(self):
        """返回原生 (一致 Delaunay, 一致 Gabriel) 判定。"""
        return self._state.get_criteria_status()


class PlanarDelaunayRefiner2(_PlanarMeshingSteps2):
    """按原生最小角/最大边长条件逐步细化；不进行 Lloyd 优化。

    默认 seeds=None 时沿用外环减孔、普通曲线不改变域的规则。显式指定
    seed_mode='include'/'exclude' 时，按 CGAL 约束连通分量纳入或排除
    种子所在区域（此时孔环亦只是边界屏障）。不能在约束边或顶点上设种子。
    """

    def __init__(self, boundary, points=None, holes=None, curves=None, *, maxlength=None,
                 min_angle=None, seeds=None, seed_mode=None):
        from sindre_cgal import _planar_meshing_steps

        if seed_mode not in (None, "include", "exclude"):
            raise ValueError("seed_mode must be None, 'include', or 'exclude'")
        marks = np.empty((0, 2)) if seeds is None else np.asarray(seeds, dtype=np.float64, order="C")
        if marks.shape == (0,):
            marks = marks.reshape(0, 2)
        if marks.ndim != 2 or marks.shape[1] != 2:
            raise ValueError("Expected (N,2) seed coordinates")
        self._state = _planar_meshing_steps.PlanarDelaunayRefiner2(
            *_constraint_arrays(boundary, points, holes, curves),
            None if min_angle is None else float(min_angle),
            0.0 if maxlength is None else float(maxlength),
            marks, {None: 0, "include": 1, "exclude": 2}[seed_mode],
        )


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
