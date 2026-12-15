"""CGAL VSA 曲面代理与可选三角网格近似。"""

from operator import index
from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray

from ._mesh_query import _query_mesh_arrays


class SurfaceApproximation(NamedTuple):
    """原面标签、代理法向、可选网格及提取状态。"""

    face_labels: NDArray[np.int32]
    proxy_normals: NDArray[np.float64]
    mesh: tuple[NDArray[np.float64], NDArray[np.int32]] | None
    reconstruction_status: str


def approximate_surface_vsa(
    mesh, *, max_proxies, iterations=20, min_error_drop=0.0, seeding="hierarchical",
    reconstruct=False, subdivision_ratio=5.0, optimize_anchors=True, error_metric="l21",
):
    """以 CGAL Variational Shape Approximation 拟合三角曲面的法向代理。

    输入为连通的有向流形三角壳；允许有边界，无自相交或孤立顶点，闭壳需朝外。
    max_proxies 是上限，范围 1 到 max(1, 面数//3)；CGAL 可在误差下降不足时
    早停。min_error_drop=0 使用 CGAL 自动阈值。代理顺序与标签对应，
    默认 l21 返回 CGAL 原始 L2,1 法向，可能为零。l2 使用原生距离到平面指标，
    返回拟合平面的单位法向，方向符号不保证朝外。两者均不修改输入。
    seeding 支持 hierarchical 和 incremental，不改变全局随机状态。

    reconstruct=True 时要求上游确认是有向二维流形，并复查实际 float64 三角
    网格无退化或自相交，且边界环数和欧拉示性数与输入相同。这不保证形状误差
    或逐点对应。失败仍返回聚类，mesh=None，状态为 cgal_non_manifold、
    degenerate_proxies、invalid_output 或 different_topology；未请求为 not_requested。
    subdivision_ratio 以平均边长为参考，仅在提取网格时生效。
    """
    from ._surface_approximation import run

    if isinstance(max_proxies, (bool, np.bool_)) or isinstance(iterations, (bool, np.bool_)):
        raise TypeError("max_proxies and iterations must be integers, not booleans")
    max_proxies, iterations = index(max_proxies), index(iterations)
    if not 1 <= max_proxies <= np.iinfo(np.int32).max or not 1 <= iterations <= 2048:
        raise ValueError("Invalid VSA proxy budget or iteration count")
    if not isinstance(reconstruct, (bool, np.bool_)) or not isinstance(optimize_anchors, (bool, np.bool_)):
        raise TypeError("reconstruct and optimize_anchors must be booleans")
    methods = {"hierarchical": 0, "incremental": 1}
    if not isinstance(seeding, str) or seeding not in methods:
        raise ValueError("Expected VSA seeding hierarchical or incremental")

    metrics = {"l21": 0, "l2": 1}
    if not isinstance(error_metric, str) or error_metric not in metrics:
        raise ValueError("Expected VSA error_metric l21 or l2")

    v, f = _query_mesh_arrays(mesh)
    labels, normals, out_v, out_f, status = run(
        v, f, max_proxies, iterations, float(min_error_drop), methods[seeding],
        bool(reconstruct), float(subdivision_ratio), bool(optimize_anchors), metrics[error_metric],
    )
    names = (
        "not_requested", "ready", "degenerate_proxies",
        "cgal_non_manifold", "invalid_output", "different_topology",
    )
    return SurfaceApproximation(labels, normals, (out_v, out_f) if status == 1 else None, names[status])
