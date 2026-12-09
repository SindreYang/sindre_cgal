from typing import Tuple
from typing import Union

import numpy as np
from compas.geometry import Point
from compas.geometry import Vector

from compas_cgal import _reconstruction  # type: ignore

from .types import FloatNx3
from .types import IntNx3


def advancing_front_surface_reconstruction(points, *, radius_ratio_bound=5.0, beta=0.52):
    """从无须法线的点集重建三角曲面，返回 (M,3) 原始顶点行索引。

    points 是有限的 (N,3) 坐标，不允许重复点或共线点集；平面点集可用。
    radius_ratio_bound 为正数；beta 为候选二面角楔形的半角，单位弧度，
    接受 (0, pi/2) 范围。不会创建或移动顶点；允许开边界和未使用点，
    不保证封闭、无孔或使用全部输入点。没有有效面时抛出 RuntimeError。
    """
    from compas_cgal import _advancing_front

    P = np.asarray(points, dtype=np.float64, order="C")
    return _advancing_front.reconstruct(P, float(radius_ratio_bound), float(beta))


def poisson_surface_reconstruction(
    points: Union[list[Point], FloatNx3],
    normals: Union[list[Vector], FloatNx3],
    sm_angle: float = 20.0,
    sm_radius: float = 30.0,
    sm_distance: float = 0.375,
) -> Tuple[FloatNx3, IntNx3]:
    """Reconstruct a surface from a point cloud using the Poisson surface reconstruction algorithm.

    Parameters
    ----------
    points
        The points of the point cloud.
    normals
        The normals of the point cloud.
    sm_angle : float, optional
        Surface meshing angle bound in degrees.
        Controls the minimum angle of triangles in the output mesh.
        Default is 20.0.
    sm_radius : float, optional
        Surface meshing radius bound as a factor of average spacing.
        Controls the size of triangles relative to the point cloud density.
        Larger values result in coarser meshes with fewer vertices.
        Default is 30.0.
    sm_distance : float, optional
        Surface meshing approximation error bound as a factor of average spacing.
        Controls how closely the mesh approximates the implicit surface.
        Larger values result in coarser meshes with fewer vertices that may deviate more from the original point cloud.
        Default is 0.375.

    Returns
    -------
    tuple[numpy.ndarray]
        The vertices and faces of the reconstructed surface.

    Raises
    ------
    ValueError
        If points or normals are not 3D
        If number of points and normals don't match
        If less than 3 points are provided
        If points are not well-distributed for reconstruction
    RuntimeError
        If the reconstruction algorithm fails

    Notes
    -----
    The Poisson surface reconstruction algorithm requires:
    1. A sufficiently dense point cloud
    2. Well-oriented normals
    3. Points distributed across a meaningful surface

    The surface meshing parameters (sm_angle, sm_radius, sm_distance) control the quality and
    density of the output mesh. Increasing sm_radius and sm_distance will typically result in
    fewer mesh vertices, which can help filter out vertices that don't belong to the original
    point cloud, but may also reduce detail.

    Examples
    --------
    >>> points = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
    >>> normals = [[0, 0, 1], [0, 0, 1], [0, 0, 1], [0, 0, 1]]
    >>> V, F = poisson_surface_reconstruction(points, normals)
    >>> # Use larger sm_radius and sm_distance to reduce mesh complexity
    >>> V, F = poisson_surface_reconstruction(points, normals, sm_radius=50.0, sm_distance=0.5)
    """
    # Convert input to numpy arrays with proper type and memory layout
    P = np.asarray(points, dtype=np.float64, order="C")
    N = np.asarray(normals, dtype=np.float64, order="C")

    # Input validation
    if P.ndim != 2 or P.shape[1] != 3:
        raise ValueError("Points must be an Nx3 array")
    if N.ndim != 2 or N.shape[1] != 3:
        raise ValueError("Normals must be an Nx3 array")
    if P.shape[0] != N.shape[0]:
        raise ValueError("Number of points and normals must match")
    if len(P) < 3:
        raise ValueError("At least 3 points are required")

    if not np.isfinite(P).all() or not np.isfinite(N).all():
        raise ValueError("Points and normals must be finite")

    # 先逐行缩放，避免很大或很小的正常向量在求范数时溢出或下溢。
    scale = np.max(np.abs(N), axis=1, keepdims=True)
    if np.any(scale == 0):
        raise ValueError("Normals must be nonzero")
    N = N / scale
    N = N / np.linalg.norm(N, axis=1, keepdims=True)

    try:
        return _reconstruction.poisson_surface_reconstruction(P, N, sm_angle, sm_radius, sm_distance)
    except RuntimeError as e:
        raise RuntimeError(f"Poisson surface reconstruction failed: {str(e)}")


def pointset_outlier_removal(
    points: Union[list[Point], FloatNx3],
    nnnbrs: int = 10,
    radius: float = 1.0,
) -> FloatNx3:
    """Remove outliers from a point cloud using the point set outlier removal algorithm.

    Parameters
    ----------
    points
        The points of the point cloud.
    nnnbrs
        The number of nearest neighbors to consider for each point.
    radius
        The radius of the sphere to consider for each point as a multiplication factor of the average point spacing.

    Returns
    -------
    numpy.ndarray
        The points of the point cloud without outliers.

    """
    P = np.asarray(points, dtype=np.float64, order="C")
    return _reconstruction.pointset_outlier_removal(P, nnnbrs, radius)


def pointset_reduction(
    points: Union[list[Point], FloatNx3],
    spacing: float = 2,
) -> FloatNx3:
    """Reduce a point cloud with CGAL grid simplification.

    Parameters
    ----------
    points
        The points of the point cloud.
    spacing
        The cell size.

    Returns
    -------
    numpy.ndarray
        The vectors of the point cloud.

    """
    P = np.asarray(points, dtype=np.float64, order="C")
    return _reconstruction.pointset_reduction(P, spacing)


def pointset_smoothing(
    points: Union[list[Point], FloatNx3],
    neighbors: int = 8,
    iterations: int = 1,
) -> FloatNx3:
    """Remove outliers from a point cloud using the point set outlier removal algorithm.

    Parameters
    ----------
    points
        The points of the point cloud.
    neighbors
        The number of nearest neighbors to consider for each point.

    Returns
    -------
    numpy.ndarray
        The vectors of the point cloud.

    """
    P = np.asarray(points, dtype=np.float64, order="C")
    return _reconstruction.pointset_smoothing(P, neighbors, iterations)


def pointset_normal_estimation(
    points: Union[list[Point], FloatNx3],
    neighbors: int = 8,
    erase: bool = False,
) -> Tuple[FloatNx3, FloatNx3]:
    """估计点云法线并用最小生成树统一方向。

    Parameters
    ----------
    points
        至少三个有限三维点。
    neighbors
        0 表示自动估算搜索半径；固定邻居数必须至少为 2。
    erase
        Erase points that are not oriented properly.

    Returns
    -------
    numpy.ndarray
        The vectors of the point cloud.

    """
    P = np.asarray(points, dtype=np.float64, order="C")
    return _reconstruction.pointset_normal_estimation(P, neighbors, erase)
