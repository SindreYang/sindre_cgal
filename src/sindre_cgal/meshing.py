from __future__ import annotations

from operator import index

import numpy as np
from compas.plugins import plugin

from sindre_cgal import _meshing  # type: ignore
from sindre_cgal import _types_std  # noqa: F401  # type: ignore

from ._mesh_query import _query_mesh_arrays
from .types import VerticesFaces
from .types import VerticesFacesNumpy


@plugin(category="trimesh", pluggable_name="trimesh_remesh")
def trimesh_remesh(
    mesh: VerticesFaces,
    target_edge_length: float | None = None,
    number_of_iterations: int = 10,
    do_project: bool = True,
    protect_boundary: bool = False,
    protect_sharp_edges_angle_deg: float = 0.0,
    keep_points=None,
    *,
    adaptive: bool = False,
    min_edge_length: float | None = None,
    max_edge_length: float | None = None,
    tolerance: float | None = None,
) -> VerticesFacesNumpy:
    """原生 CGAL 各向同性重网格化，支持均匀及曲率自适应尺寸场。

    Args:
        mesh: 有向流形三角网格 (vertices, faces)，不修改输入。
        target_edge_length: 均匀模式目标边长；0 禁用拆边和塌边，仍可翻边、松弛和投影。自适应模式不使用。
        number_of_iterations: 迭代次数，均匀模式 0～1000，自适应模式 1～1000。
        do_project: 将新顶点投影到原始曲面。
        protect_boundary: 冻结边界边，不拆分或折叠。
        protect_sharp_edges_angle_deg: 锐边二面角阈值（度），0 禁用。
        keep_points: 按坐标固定已有顶点的 (K,3) 数组；均匀模式也接受空列表及扁平 XYZ。
        adaptive: 是否启用 CGAL Adaptive_sizing_field。
        min_edge_length: 自适应目标尺寸下限。
        max_edge_length: 自适应目标尺寸上限。
        tolerance: 曲率尺寸场的误差参数，非最终 Hausdorff 保证。

    Returns:
        VerticesFacesNumpy: 新顶点和三角面，不保证原始索引不变。

    Raises:
        ValueError: 参数、网格或受保护边不满足 CGAL 前置条件。

    Notes:
        长度、容差使用模型坐标单位；尺寸范围不是每条输出边的硬限制。
        CGAL 的 protect_constraints 同时保护开放边界；锐边保护启用时
        开放边界也受保护。过长的受保护边须显式预细分或调整尺寸，
        不自动改变冻结边界。算法不负责补洞、自交修复或临床精度验收。
    """
    V, F = _query_mesh_arrays(mesh)
    if not len(V) or not len(F):
        raise ValueError("Empty triangle mesh")
    if any(not isinstance(x, (bool, np.bool_)) for x in (adaptive, do_project, protect_boundary)):
        raise ValueError("Expected boolean mode and protection flags")
    if isinstance(number_of_iterations, (bool, np.bool_)):
        raise ValueError("number_of_iterations must be an integer")
    number_of_iterations = index(number_of_iterations)
    min_iterations = 1 if adaptive else 0
    if not min_iterations <= number_of_iterations <= 1000:
        raise ValueError(f"number_of_iterations must be in [{min_iterations},1000]")
    if adaptive:
        if target_edge_length is not None or any(x is None for x in (min_edge_length, max_edge_length, tolerance)):
            raise ValueError("Adaptive mode requires min_edge_length, max_edge_length and tolerance only")
        target_edge_length = 0.0
        lo, hi, tol = map(float, (min_edge_length, max_edge_length, tolerance))
        if not np.isfinite([lo, hi, tol]).all() or not 0 < lo <= hi or tol <= 0:
            raise ValueError("Invalid adaptive sizing")
    else:
        if target_edge_length is None or any(x is not None for x in (min_edge_length, max_edge_length, tolerance)):
            raise ValueError("Uniform mode requires target_edge_length only")
        target_edge_length = float(target_edge_length)
        if not np.isfinite(target_edge_length) or target_edge_length < 0:
            raise ValueError("Invalid target_edge_length")
        lo = hi = tol = 0.0
    angle = float(protect_sharp_edges_angle_deg)
    if not np.isfinite(angle) or not 0 <= angle <= 180:
        raise ValueError("Invalid sharp edge angle")
    if keep_points is None:
        keep_points = np.empty((0, 3), dtype=np.float64)
    keep_points = np.asarray(keep_points, dtype=np.float64, order="C")
    if not adaptive:
        keep_points = keep_points.reshape(-1, 3)
    if keep_points.ndim != 2 or keep_points.shape[1] != 3 or not np.isfinite(keep_points).all():
        raise ValueError("keep_points must be finite (K,3)")
    return _meshing.pmp_trimesh_remesh(
        V, F, target_edge_length, number_of_iterations, bool(do_project),
        bool(protect_boundary), angle, keep_points, bool(adaptive), lo, hi, tol,
    )


def trimesh_dual(
    mesh: VerticesFaces,
    length_factor: float = 1.0,
    number_of_iterations: int = 10,
    angle_radians: float = 0.9,
    scale_factor: float = 1.0,
    fixed_vertices: list[int] = [],
) -> tuple[np.ndarray, list[list[int]]]:
    """Create a dual mesh from a triangular mesh with variable-length faces.

    Parameters
    ----------
    mesh
        The mesh to create a dual from.
    angle_radians
        Angle limit in radians for boundary vertices to remove.
    length_factor
        Length factor for remeshing.
    number_of_iterations
        Number of remeshing iterations.
    scale_factor
        Scale factor for inner vertices.
    fixed_vertices
        List of vertex indices to keep fixed during remeshing.

    Returns
    -------
    tuple
        A tuple containing:

        - Remeshed mesh vertices as an Nx3 numpy array.
        - Remeshed mesh faces as an Mx3 numpy array.
        - Dual mesh vertices as an Nx3 numpy array.
        - Variable-length faces as a list of lists of vertex indices.

    Notes
    -----
    This dual mesh implementation includes proper boundary handling by:
    1. Creating vertices at face centroids of the primal mesh
    2. Creating additional vertices at boundary edge midpoints
    3. Creating proper connections for boundary edges

    """
    V, F = mesh
    V = np.asarray(V, dtype=np.float64, order="C")
    F = np.asarray(F, dtype=np.int32, order="C")
    fixed_vertices = np.asarray(fixed_vertices, dtype=np.int32, order="C")  # type: ignore
    return _meshing.pmp_trimesh_remesh_dual(V, F, fixed_vertices, length_factor, number_of_iterations, angle_radians, scale_factor)
