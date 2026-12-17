from typing import Tuple
from typing import Union

import numpy as np
from compas.geometry import Point
from compas.geometry import Vector

from sindre_cgal import _reconstruction  # type: ignore

from .types import FloatNx3
from .types import IntNx3


def advancing_front_surface_reconstruction(points, *, radius_ratio_bound=5.0, beta=0.52):
    """从无须法线的点集重建三角曲面，返回 (M,3) 原始顶点行索引。

    points 是有限的 (N,3) 坐标，不允许重复点或共线点集；平面点集可用。
    radius_ratio_bound 为正数；beta 为候选二面角楔形的半角，单位弧度，
    接受 (0, pi/2) 范围。不会创建或移动顶点；允许开边界和未使用点，
    不保证封闭、无孔或使用全部输入点。没有有效面时抛出 RuntimeError。
    """
    from sindre_cgal import _advancing_front

    P = np.asarray(points, dtype=np.float64, order="C")
    return _advancing_front.reconstruct(P, float(radius_ratio_bound), float(beta))


def scale_space_surface_reconstruction(
    points,
    *,
    iterations=2,
    smoothing_radius=None,
    max_edge_length=0.0,
    radius_ratio_bound=5.0,
    beta=0.52,
    mesher="advancing_front",
    alpha_radius=None,
    force_manifold=False,
    smoother="weighted_pca",
    jet_neighbors=None,
    return_shells=False,
    border_angle=None,
):
    """对带噪点云进行尺度空间重建，返回平滑后的 (N,3) 坐标与 (M,3) 面索引。

    默认使用密度加权 PCA 平滑，再通过所选算法连接点。顶点数量及行号不变，
    原始数组不修改，不需要法线；面索引也可用于输入坐标，以保留原始细节。
    输入须至少四个有限、不重复且不共线的点。iterations
    须为正整数；PCA 的 smoothing_radius 为坐标单位的正半径，None 表示自动估计。
    smoother="jet" 使用 CGAL 二次 Jet 拟合，每次迭代重算近邻。
    jet_neighbors 为整数且须满足 6 <= jet_neighbors < N，默认 min(12, N-1)。
    Jet 不使用 smoothing_radius；选择 Alpha 建面时须显式提供 alpha_radius。
    默认推进前沿支持平面输入。max_edge_length 是平滑后的三角边长上限
    （坐标单位，0 表示不限），radius_ratio_bound 为正比值，beta 为
    (0, pi/2) 内的弧度值；这三个选项只用于推进前沿。
    mesher="alpha_shape" 要求原始和平滑后的点集均不共面。alpha_radius
    是正半径（坐标单位，不是平方半径），None 表示使用平滑邻域半径。
    Alpha 模式默认保留原生双面薄片及非流形面。显式 force_manifold=True
    允许原生算法删面、去除薄片的其中一侧，并复检结果的流形及绕序。
    Alpha 模式可设 return_shells=True，返回四元组 (顶点, 面, 壳起止索引, 舍弃面)。
    壳起止索引是由零开始、以总面数结束的原生分组；舍弃面引用原始点行。
    force_manifold=True 时 border_angle 可设成 (0,180] 内的度数，默认 45°。
    面顺序以及并列候选的选择由原生建面器决定，不保证逐面可重复。
    允许开口和未使用点，不保证水密或无自交。流形清理后可能不剩任何面；
    无有效面或平滑退化时抛出 RuntimeError，不回退到未平滑网格。
    """
    from operator import index

    from sindre_cgal import _scale_space

    if isinstance(iterations, (bool, np.bool_)):
        raise TypeError("iterations must be an integer, not a boolean")
    steps = index(iterations)
    if not 1 <= steps <= np.iinfo(np.int32).max:
        raise ValueError("iterations must fit in a positive 32-bit integer")
    radius = 0.0 if smoothing_radius is None else float(smoothing_radius)
    if smoothing_radius is not None and not radius > 0:
        raise ValueError("smoothing_radius must be positive or None")
    if smoother not in ("weighted_pca", "jet"):
        raise ValueError("smoother must be 'weighted_pca' or 'jet'")
    neighbors = 0
    if smoother == "jet":
        if smoothing_radius is not None:
            raise ValueError("Jet smoothing does not accept smoothing_radius")
        neighbors = -1
        if jet_neighbors is not None:
            if isinstance(jet_neighbors, (bool, np.bool_)):
                raise TypeError("jet_neighbors must be an integer, not a boolean")
            neighbors = index(jet_neighbors)
            if not 6 <= neighbors <= np.iinfo(np.int32).max:
                raise ValueError("jet_neighbors must be at least 6 and fit in a 32-bit integer")
    elif jet_neighbors is not None:
        raise ValueError("jet_neighbors requires smoother='jet'")
    if mesher not in ("advancing_front", "alpha_shape"):
        raise ValueError("mesher must be 'advancing_front' or 'alpha_shape'")
    if smoother == "jet" and mesher == "alpha_shape" and alpha_radius is None:
        raise ValueError("Jet smoothing with alpha-shape meshing requires explicit alpha_radius")
    if not isinstance(force_manifold, (bool, np.bool_)):
        raise TypeError("force_manifold must be a boolean")
    alpha = 0.0 if alpha_radius is None else float(alpha_radius)
    if alpha_radius is not None and not alpha > 0:
        raise ValueError("alpha_radius must be positive or None")
    if not isinstance(return_shells, (bool, np.bool_)):
        raise TypeError("return_shells must be boolean")
    if (return_shells or border_angle is not None) and mesher!="alpha_shape":
        raise ValueError("Shell diagnostics require alpha_shape")
    if border_angle is not None and not force_manifold:
        raise ValueError("border_angle requires force_manifold=True")
    angle=45.0 if border_angle is None else float(border_angle)
    if not np.isfinite(angle) or not (0.<angle<=180.):
        raise ValueError("border_angle must be in (0,180]")
    P = np.asarray(points, dtype=np.float64, order="C")
    args=(
        P,
        steps,
        radius,
        float(max_edge_length),
        float(radius_ratio_bound),
        float(beta),
        mesher == "alpha_shape",
        alpha,
        bool(force_manifold),
        neighbors,
    )
    if return_shells or border_angle is not None:
        result=_scale_space.reconstruct_data(*args,bool(return_shells),angle)
        return result if return_shells else result[:2]
    return _scale_space.reconstruct(*args)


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
    *,
    max_remove_percent: float = 100.0,
    neighbor_radius=None,
) -> FloatNx3:
    """Remove outliers from a point cloud using the point set outlier removal algorithm.

    Parameters
    ----------
    points
        The points of the point cloud.
    nnnbrs
        The number of nearest neighbors to consider for each point.
    radius
        RMS nearest-neighbor distance threshold, expressed as a multiple of
        average point spacing. This is not a spherical query radius.
        Zero disables the distance criterion and uses only the percentage.
    max_remove_percent
        CGAL percentage limit in [0, 100] before rounding to whole points.
        By default (100), only the distance criterion applies when nonzero.
        CGAL rounds the minimum number of retained points down, so the
        removed count may round up. Zero percent removes no points.
    neighbor_radius
        Optional positive spherical search radius in coordinate units, distinct
        from the RMS distance threshold. CGAL may fall back to nearest points
        where the ball is sparse.

    Returns
    -------
    numpy.ndarray
        The points of the point cloud without outliers.

    """
    P = np.asarray(points, dtype=np.float64, order="C")
    return _reconstruction.pointset_outlier_removal(P, nnnbrs, radius, max_remove_percent,
                                                 _positive_radius(neighbor_radius))


def pointset_reduction(
    points: Union[list[Point], FloatNx3],
    spacing: float = 2,
    *,
    min_points_per_cell=1,
    return_indices=False,
) -> FloatNx3:
    """按格子取原始代表点；可按最小占用过滤稀疏格。

    return_indices=True 时返回保留点的 int32 原始行号（升序）而非坐标。
    min_points_per_cell 大于 1 时，CGAL 保留达到规定占用时的代表点，
    不保证选择格内的第一个点或质心。
    """
    if not isinstance(return_indices, (bool, np.bool_)):
        raise TypeError("return_indices must be bool")
    minimum = _positive_int32(min_points_per_cell, "min_points_per_cell")
    P = np.asarray(points, dtype=np.float64, order="C")
    if minimum == 1 and not return_indices:
        return _reconstruction.pointset_reduction(P, spacing)

    from sindre_cgal import _pointset_modes

    indices = _pointset_modes.grid_indices(P, float(spacing), minimum)
    return indices if return_indices else P[indices]


def _positive_int32(value, name):
    """拒绝浮点截断、布尔值及超过原生索引范围的控制参数。"""
    from operator import index

    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be an integer, not a boolean")
    value = index(value)
    if not 1 <= value <= np.iinfo(np.int32).max:
        raise ValueError(f"{name} must fit in a positive 32-bit integer")
    return value


def get_pointset_hierarchy_indices(points, *, cluster_size=10, maximum_variation=1.0 / 3.0):
    """按局部密度和表面变化自适应降采样，返回递增的原始 int32 行号。

    输入为非空有限 (N,3) 坐标。算法按簇大小与变化量分裂，优先保留
    各簇中最接近重心的输入点；退化且无法拆分的簇可只保留一个代表。
    cluster_size 是正整数，maximum_variation 在 (0, 1/3] 内。
    不修改输入，也不承诺固定保留比例；可用行号同步筛选颜色、法线等属性。
    """
    from sindre_cgal import _pointset_processing

    P = np.asarray(points, dtype=np.float64, order="C")
    size = _positive_int32(cluster_size, "cluster_size")
    return _pointset_processing.hierarchy_indices(P, size, float(maximum_variation))


def get_pointset_poisson_indices(
    points, *, target_count, dimension=2, maximum_radius=None, progressive=False
):
    """通过 CGAL Poisson 消除选择定量原始点，返回 int32 原行号。

    输入为有限、互异的 (N,3) 坐标；target_count 为正且小于 N。
    dimension 表示采样域：2 表面、3 体域，均使用三维点。
    maximum_radius 使用坐标单位；None 使用 CGAL 包围盒半径规则，
    轴对齐平面等零体积或不能安全计算默认半径的输入须给出正半径。
    普通模式按原行号排序；渐进模式保留原生选点顺序，便于取较稀疏的前缀。
    不移动输入点，不保证任意输入的最小点间距。
    """
    from sindre_cgal import _pointset_processing

    if not isinstance(progressive, (bool, np.bool_)):
        raise TypeError("progressive must be a boolean")
    target = _positive_int32(target_count, "target_count")
    dim = _positive_int32(dimension, "dimension")
    radius = 0.0 if maximum_radius is None else float(maximum_radius)
    if maximum_radius is not None and not radius > 0.0:
        raise ValueError("maximum_radius must be positive or None")
    P = np.asarray(points, dtype=np.float64, order="C")
    return _pointset_processing.poisson_indices(P, target, dim, radius, bool(progressive))


def pointset_wlop_regularization(
    points, *, retain_percentage=20.0, neighbor_radius=None, iterations=35, require_uniform_sampling=False
):
    """按 WLOP 对无向点云降采样并去噪，返回新的 (M,3) float64 坐标。

    输入至少三个不同的有限三维点，不修改输入。M 为保留百分比乘点数后
    向下取整，结果必须至少有一个点。neighbor_radius 为坐标单位下的
    正半径，None 采用 CGAL 的八倍平均间距规则。iterations 为正整数。
    require_uniform_sampling=True 启用原始点密度补偿。
    采样初始化由 CGAL 随机化；输出不是输入点的子集，不返回原行号。
    """
    from sindre_cgal import _pointset_processing

    if not isinstance(require_uniform_sampling, (bool, np.bool_)):
        raise TypeError("require_uniform_sampling must be a boolean")
    steps = _positive_int32(iterations, "iterations")
    radius = 0.0 if neighbor_radius is None else float(neighbor_radius)
    if neighbor_radius is not None and not radius > 0:
        raise ValueError("neighbor_radius must be positive or None")
    P = np.asarray(points, dtype=np.float64, order="C")
    return _pointset_processing.wlop(P, float(retain_percentage), radius, steps, bool(require_uniform_sampling))


def pointset_bilateral_smoothing(
    points, normals, *, neighbors=12, neighbor_radius=None, sharpness_angle=30.0, iterations=1
):
    """按局部法线方向做双边去噪，返回同顺序的 (points, normals) 两个 (N,3) 数组。

    需要至少三个有限三维点、非零空间跨度及对应的有限非零已定向法线。
    输入不修改，法线归一化后参与过滤，输出为更新后的单位法线；不会
    自动统一法线朝向，不新增或删除点。neighbors 至少为 2，小样本时
    不超过 N-1。neighbor_radius 为正时优先查询该半径内的点；稀疏处
    CGAL 会补近邻，因此不是硬截断。None 表示按近邻数查询。
    sharpness_angle 以度为单位，在 (0,90)
    内，较小角度更抑制跨折边混合。多次迭代会重新查询近邻。
    """
    from sindre_cgal import _pointset_processing

    k = _positive_int32(neighbors, "neighbors")
    steps = _positive_int32(iterations, "iterations")
    radius = 0.0 if neighbor_radius is None else float(neighbor_radius)
    if neighbor_radius is not None and not radius > 0:
        raise ValueError("neighbor_radius must be positive or None")
    P = np.asarray(points, dtype=np.float64, order="C")
    N = np.asarray(normals, dtype=np.float64, order="C")
    return _pointset_processing.bilateral(P, N, k, radius, float(sharpness_angle), steps)


def pointset_edge_aware_upsampling(
    points, normals, *, target_count, neighbor_radius=None, sharpness_angle=30.0, edge_sensitivity=1.0
):
    """利用已定向法线做保边上采样，返回 (points, normals) 两个 (target_count,3) 数组。

    输入至少三个互异有限三维点，以及逐行对应的非零已定向法线。原始
    坐标与顺序不变，新点追加到末尾，两组法线均以单位向量输出。
    target_count 含原始点，不能小于原点数。sharpness_angle 为 [0,90]
    度，edge_sensitivity 为 [0,1]。neighbor_radius 是初始邻域半径，
    None 从平均点间距的三倍开始，必要时增大到内部网格容量允许的范围。
    显式半径小于平均点间距时沿用 CGAL 的三倍间距规则；若仍使网格
    过大则报错。本函数不返回未达到目标的部分结果。
    """
    from sindre_cgal import _pointset_processing

    target = _positive_int32(target_count, "target_count")
    radius = 0.0 if neighbor_radius is None else float(neighbor_radius)
    if neighbor_radius is not None and not radius > 0:
        raise ValueError("neighbor_radius must be positive or None")
    P = np.asarray(points, dtype=np.float64, order="C")
    N = np.asarray(normals, dtype=np.float64, order="C")
    return _pointset_processing.edge_upsample(
        P, N, target, radius, float(sharpness_angle), float(edge_sensitivity)
    )


def pointset_smoothing(
    points: Union[list[Point], FloatNx3],
    neighbors: int = 8,
    iterations: int = 1,
    *,
    neighbor_radius=None,
    degree_fitting=2,
    degree_monge=2,
) -> FloatNx3:
    """以 Jet 局部曲面投影去噪，保持点数和顺序。

    球形查询可指定正半径，稀疏区补足互异的近邻，并始终以待处理的点
    为 CGAL 拟合的原点。默认固定邻居数与二次拟合不变。
    拟合阶数 1 到 4，Monge 阶数不大于拟合阶。
    """
    P = np.asarray(points, dtype=np.float64, order="C")
    return _reconstruction.pointset_smoothing(
        P, neighbors, iterations, _positive_radius(neighbor_radius),
        _positive_int32(degree_fitting, "degree_fitting"), _positive_int32(degree_monge, "degree_monge")
    )


def pointset_normal_estimation(
    points: Union[list[Point], FloatNx3],
    neighbors: int = 8,
    erase: bool = False,
    *,
    method="pca",
    offset_radius=None,
    convolution_radius=None,
    convolution_k=None,
    neighbor_radius=None,
    degree_fitting=2,
) -> Tuple[FloatNx3, FloatNx3]:
    """估计点云法线并用最小生成树统一方向。

    默认 method="pca" 行为不变。"jet" 以二次曲面拟合，要求至少六个
    互异、非共线采样点和五个近邻。"vcm" 用 Voronoi 协方差估计，要求
    至少四个互异、非共线的点；offset_radius 必填，convolution_radius
    为可选平滑半径，默认 0（不卷积）。VCM 半径均使用坐标长度单位。
    PCA/Jet 可用正 neighbor_radius 来指定球形查询，稀疏区会补足近邻；
    Jet 可指定拟合阶数。VCM 也可使用 convolution_k 的固定邻居数卷积，
    与卷积半径互斥。返回成对的点、法线；MST 可以重排，不保证整体朝外。

    Parameters
    ----------
    points
        至少三个有限三维点。
    neighbors
        仅 PCA 的 0 表示自动搜索半径。固定近邻至少为 2（Jet 至少为 5）；
        VCM 的该参数用于 MST 定向，不替代卷积半径。
    erase
        Erase points that are not oriented properly.

    Returns
    -------
    numpy.ndarray
        The vectors of the point cloud.

    """
    P = np.asarray(points, dtype=np.float64, order="C")
    if method not in ("pca", "jet", "vcm"):
        raise ValueError("method must be 'pca', 'jet' or 'vcm'")
    if method != "vcm" and (offset_radius is not None or convolution_radius is not None
                             or convolution_k is not None):
        raise ValueError("Offset and convolution parameters are only for VCM")
    if convolution_radius is not None and convolution_k is not None:
        raise ValueError("Specify only one VCM convolution neighborhood")
    degree = _positive_int32(degree_fitting, "degree_fitting")
    if method != "jet" and degree != 2:
        raise ValueError("degree_fitting is only for Jet")
    radius = _positive_radius(neighbor_radius)
    if method == "vcm" and radius != 0.0:
        raise ValueError("neighbor_radius is only for PCA or Jet")
    if method == "pca":
        return _reconstruction.pointset_normal_estimation(P, neighbors, erase, radius)

    from sindre_cgal import _advanced_normals

    k = _positive_int32(neighbors, "neighbors")
    if method == "vcm" and offset_radius is None:
        raise ValueError("offset_radius is required for VCM")
    offset = 0.0 if offset_radius is None else float(offset_radius)
    convolution = 0.0 if convolution_radius is None else float(convolution_radius)
    convolve_k = 0 if convolution_k is None else _positive_int32(convolution_k, "convolution_k")
    return _advanced_normals.estimate(P, k, erase, method == "vcm", offset, convolution,
                                      radius, degree, convolve_k)


def get_pointset_random_indices(points, *, removed_percentage):
    """CGAL 原生随机删除百分比，返回按原输入顺序排列的保留行号。

    比例为 [0,100]；CGAL 将保留数向下取整。不改输入，不承诺随机结果可重现。
    """
    from sindre_cgal import _pointset_modes

    return _pointset_modes.random_indices(np.asarray(points, dtype=np.float64, order="C"), float(removed_percentage))


def get_pointset_clusters(points, *, neighbor_radius=None, return_adjacencies=False, attraction_factor=2.0):
    """以半径连通关系标记每个原始点；返回 int32 标签。

    neighbor_radius 默认取包围盒对角线 1%。return_adjacencies=True 时返回
    (labels, links)，links 为按行排序的 (K,2) 无向簇边；跨簇边使用
    attraction_factor * neighbor_radius 的更大半径。不作簇大小过滤。
    """
    from sindre_cgal import _pointset_modes

    if not isinstance(return_adjacencies, (bool, np.bool_)):
        raise TypeError("return_adjacencies must be bool")
    radius = _positive_radius(neighbor_radius)
    labels, links = _pointset_modes.clusters(
        np.asarray(points, dtype=np.float64, order="C"), radius, bool(return_adjacencies), float(attraction_factor)
    )
    return (labels, links) if return_adjacencies else labels


def _positive_radius(value):
    result = 0.0 if value is None else float(value)
    if value is not None and (not np.isfinite(result) or result <= 0.0):
        raise ValueError("neighbor_radius must be finite and positive or None")
    return result


def _row_ids(values, name, *, lower=0):
    x = np.asarray(values)
    if x.ndim != 1 or (len(x) and x.dtype.kind not in "iu"):
        raise TypeError(f"{name} must be a one-dimensional integer array")
    if x.size and (int(x.min()) < lower or int(x.max()) > np.iinfo(np.int32).max):
        raise ValueError(f"{name} contains an out-of-range ID")
    return np.ascontiguousarray(x, dtype=np.int32).reshape(-1, 1)


def orient_pointset_normals_mst(points, normals, *, neighbors=8, neighbor_radius=None, seed_indices=None):
    """定向已有法线，返回原始行顺序的 (normals, oriented_mask)。

    seed_indices 保留这些行已有的方向并从其传播；None 使用 CGAL 默认源。
    neighbor_radius 可指定球形查询（稀疏位置沿用 CGAL 小邻域补足）。
    不估计新法线，输出已归一化；无法连接种子的法线不算已定向。
    """
    from sindre_cgal import _pointset_modes

    seeds = _row_ids([] if seed_indices is None else seed_indices, "seed_indices")
    normals, oriented = _pointset_modes.orient_mst(
        np.asarray(points, dtype=np.float64, order="C"),
        np.asarray(normals, dtype=np.float64, order="C"),
        _positive_int32(neighbors, "neighbors"),
        _positive_radius(neighbor_radius),
        seeds,
    )
    return normals, oriented.astype(bool)


def orient_pointset_normals_scanline(points, normals, *, scanline_ids=None, scan_angles=None):
    """按原始扫描顺序定向法线，返回同顺序的单位法线。

    scanline_ids 可以重复，但相邻扫描线 ID 必须不同；scan_angles 逐点给出
    采集角（度）。两者均可省略，由 CGAL 推断行及扫描方向。扫描线先后
    顺序必须正确，不能把无序点云传入本函数；短段和退化段会被明确拒绝。
    """
    from sindre_cgal import _pointset_structure

    ids = _row_ids([] if scanline_ids is None else scanline_ids, "scanline_ids", lower=-(2**31))
    angles = np.asarray([] if scan_angles is None else scan_angles, dtype=np.float64, order="C")
    if angles.ndim != 1:
        raise ValueError("scan_angles must be one-dimensional")
    return _pointset_structure.orient_scanline(
        np.asarray(points, dtype=np.float64, order="C"),
        np.asarray(normals, dtype=np.float64, order="C"),
        ids,
        angles.reshape(-1, 1),
    )


def structure_pointset_planes(points, normals, planes, plane_indices, *, epsilon, attraction_factor=3.0):
    """按已有平面分组进行原生结构化采样，可生成分面、边和角的点。

    planes 为 (M,4) 平面方程 ax+by+cz+d=0；plane_indices 为每点的
    零基平面号，-1 表示未分配。各平面至少 3 个非共线投影点。返回
    新点阵及法线，不保证点数或顺序与输入相同。不负责识别平面。
    """
    from sindre_cgal import _pointset_structure

    return _pointset_structure.structure_planes(
        np.asarray(points, dtype=np.float64, order="C"),
        np.asarray(normals, dtype=np.float64, order="C"),
        np.asarray(planes, dtype=np.float64, order="C"),
        _row_ids(plane_indices, "plane_indices", lower=-1),
        float(epsilon),
        float(attraction_factor),
    )


def get_pointset_vcm(points, *, offset_radius, convolution_radius=None, convolution_k=None):
    """返回逐点 Voronoi 协方差的 6 个上三角系数 (xx,xy,xz,yy,yz,zz)。

    无卷积时返回原生矩。可选择空间半径卷积，或将原生矩按固定 k 邻居
    （包括本点）相加；二者互斥。固定 k 使用安全的原生组合，不调用
    CGAL 6.2.1 中未初始化累加器的重载。
    """
    from sindre_cgal import _advanced_normals

    if convolution_radius is not None and convolution_k is not None:
        raise ValueError("Specify only one VCM convolution neighborhood")
    k = 0 if convolution_k is None else _positive_int32(convolution_k, "convolution_k")
    radius = 0.0 if convolution_radius is None else float(convolution_radius)
    return _advanced_normals.covariance(np.asarray(points, dtype=np.float64, order="C"),
                                        float(offset_radius), radius, k)


def get_pointset_vcm_feature_edges(covariances, *, threshold):
    """由 (N,6) Voronoi 协方差和原生特征边谱比阈值返回布尔掩码。"""
    from sindre_cgal import _advanced_normals

    return _advanced_normals.feature_edges(
        np.asarray(covariances, dtype=np.float64, order="C"), float(threshold)
    ).astype(bool)
