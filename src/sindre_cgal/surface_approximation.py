"""CGAL VSA 曲面代理和可选的近似网格与拟合诊断。"""

from __future__ import annotations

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


class SurfaceApproximationDetails(NamedTuple):
    """近似结果、原生拟合误差、平面、收敛证据和代理变更。"""

    approximation: SurfaceApproximation
    fit_error: float
    proxy_planes: NDArray[np.float64] | None
    converged: bool | None
    edit_log: NDArray[np.float64]


_VSA_EDITS = {"add": (0, 2), "merge": (1, 2), "split": (2, 3), "teleport": (3, 3), "diffuse": (4, 2), "best_merge": (5, 1)}


def _native_int(value, name):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be integers, not booleans")
    n = index(value)
    if not 0 <= n <= np.iinfo(np.int32).max:
        raise ValueError(f"{name} must fit nonnegative int32")
    return n


def _vsa_edits(edits):
    rows = []
    for op, *args in edits:
        if not isinstance(op, str) or op not in _VSA_EDITS:
            raise ValueError("Unknown VSA edit")
        code, length = _VSA_EDITS[op]
        if len(args) != length or len(rows) >= 2048:
            raise ValueError("Invalid number of VSA edit arguments or too many edit operations")
        slots = []
        for k, arg in enumerate(args):
            flag = (op == "teleport" and k == 2) or (op == "best_merge" and k == 0)
            if flag:
                if not isinstance(arg, (bool, np.bool_)):
                    raise TypeError(f"VSA {op} threshold flag must be boolean")
                slots.append(int(arg))
            else:
                slots.append(_native_int(arg, f"VSA {op} arguments"))
        rows.append([code, *slots, *([0] * (3 - length))])
    return np.asarray(rows, dtype=np.int32, order="C").reshape(-1, 4)


def approximate_surface_vsa(
    mesh, *, max_proxies, iterations=20, min_error_drop=0.0, seeding="hierarchical",
    reconstruct=False, subdivision_ratio=5.0, optimize_anchors=True, error_metric="l21",
    seed_relaxations=5, allow_disconnected=False, convergence_threshold=None, convergence_interval=1,
    boundary_subdivision_ratio=None, relative_to_chord=False, with_dihedral_angle=False,
    optimize_boundary_anchors=None, pca_plane=False, edits=(), return_details=False, random_seed=None,
):
    """以 CGAL Variational Shape Approximation 拟合三角曲面代理。

    原网格须为无自交或孤立顶点的有向三角流形，封闭组件需朝外。
    默认仅接受一个组件；allow_disconnected=True 为各组件独立播种，初始
    max_proxies 必须覆盖所有组件。上限为 max(1, 面数//3)。min_error_drop=0
    沿用原生规则。seeding 支持 hierarchical 和 incremental；seed_relaxations
    控制每次播种的原生松弛次数。hierarchical 和 incremental 均不改变全局随机状态。
    seeding="random" 使用 CGAL 原生随机播种，始终在一次性子进程内执行；
    可给出 0 至 2**32-1 的 random_seed，省略时自动选取。种子控制上游
    C 随机流，不承诺不同 C 运行库或构建之间的结果完全一致。
    子进程崩溃/超时按隔离异常报告，默认时限 120 秒；不自动退回其他播种方法。
    默认 l21 返回原生法向，允许零向量；l2 返回单位法向，符号不保证一致。

    convergence_threshold=(0,1) 时使用原生收敛循环；interval 必须能整除
    iterations，防止原生按整个平均区间运行而跨越总迭代上限。
    edits 在原生当前分区上依序执行，输入为以下元组：
      ("add", 数量, 松弛轮), ("merge", 保留索引, 删除索引),
      ("split", 代理索引, 份数, 松弛轮), ("teleport", 数量, 松弛轮, 跳过门槛),
      ("diffuse", 数量, 松弛轮), ("best_merge", 使用误差门槛)。
    代理索引是处理上一条编辑后的状态。编辑可超出播种预算，但不能超出
    面数//3 的上限。原生没找到匹配候选时保留结果并报告 0。

    reconstruct=True 才提取三角网格。严格复查流形、交叉和分组件的边界环数
    及欧拉示性数。处理失败保留聚类，mesh=None；不保证逐点对应或形变误差。
    subdivision_ratio、boundary_subdivision_ratio、relative_to_chord、
    with_dihedral_angle、optimize_boundary_anchors 及 pca_plane 只控制
    提取/锚点；并非其他误差度量。默认边界沿用全局锚点开关与比例。

    return_details=True 返回拟合误差（在统一缩放坐标系下）和收敛状态；
    l2 的 proxy_planes 为输入坐标系中的单位法向系数 (a,b,c,d)，
    l21 没有原生平面时返回 None。edit_log 列为操作编码、变更前/后
    数量、变更前/后误差、原生结果值、候选/选择代理两个索引；不存在是 -1。
    """
    integer_args = [
        _native_int(max_proxies, "max_proxies"), _native_int(iterations, "iterations"),
        _native_int(seed_relaxations, "seed_relaxations"), _native_int(convergence_interval, "convergence_interval"),
    ]
    max_proxies, iterations, seed_relaxations, convergence_interval = integer_args
    if max_proxies < 1 or not 1 <= iterations <= 2048 or not 1 <= seed_relaxations <= 2048 or not 1 <= convergence_interval <= 2048:
        raise ValueError("Invalid VSA proxy budget, iterations or relaxation limit")
    if optimize_boundary_anchors is None:
        optimize_boundary_anchors = optimize_anchors
    flags = (reconstruct, optimize_anchors, allow_disconnected, relative_to_chord,
             with_dihedral_angle, optimize_boundary_anchors, pca_plane, return_details)
    if any(not isinstance(flag, (bool, np.bool_)) for flag in flags):
        raise TypeError("VSA feature switches must be booleans")
    if not optimize_anchors and optimize_boundary_anchors:
        raise ValueError("Boundary anchor optimization requires optimize_anchors")
    methods = {"hierarchical": 0, "incremental": 1, "random": 2}
    if not isinstance(seeding, str) or seeding not in methods:
        raise ValueError("Expected VSA seeding hierarchical, incremental or random")
    if random_seed is not None:
        if seeding != "random":
            raise ValueError("random_seed requires VSA random seeding")
        if isinstance(random_seed, (bool, np.bool_)):
            raise TypeError("VSA random_seed must be an integer, not a boolean")
        random_seed = index(random_seed)
        if not 0 <= random_seed <= 0xFFFFFFFF:
            raise ValueError("VSA random_seed must be in [0, 2**32-1]")

    metrics = {"l21": 0, "l2": 1}
    if not isinstance(error_metric, str) or error_metric not in metrics:
        raise ValueError("Expected VSA error_metric l21 or l2")
    if convergence_threshold is not None:
        convergence_threshold = float(convergence_threshold)
        if not 0 < convergence_threshold < 1 or iterations % convergence_interval != 0:
            raise ValueError("VSA convergence threshold must be between 0 and 1; interval must divide iterations")
    v, f = _query_mesh_arrays(mesh)
    arguments = (
        v, f, max_proxies, iterations, float(min_error_drop), methods[seeding],
        bool(reconstruct), float(subdivision_ratio), bool(optimize_anchors), metrics[error_metric],
        _vsa_edits(edits), seed_relaxations, bool(allow_disconnected),
        0. if convergence_threshold is None else convergence_threshold, convergence_interval,
        float(subdivision_ratio if boundary_subdivision_ratio is None else boundary_subdivision_ratio),
        bool(relative_to_chord), bool(with_dihedral_angle),
        bool(optimize_boundary_anchors), bool(pca_plane), bool(return_details),
    )
    if seeding == "random":
        from secrets import randbits

        from .isolation import IsolatedAlgorithmPool

        seed = randbits(32) if random_seed is None else random_seed
        native = IsolatedAlgorithmPool.run_once(
            "sindre_cgal._surface_approximation:run_options", *arguments, seed,
        )
    else:
        from ._surface_approximation import run_options

        native = run_options(*arguments)
    labels, normals, out_v, out_f, status, error, planes, converged, records = native
    statuses = (
        "not_requested", "ready", "degenerate_proxies",
        "cgal_non_manifold", "invalid_output", "different_topology",
    )
    result = SurfaceApproximation(labels, normals, (out_v, out_f) if status == 1 else None, statuses[status])
    if not return_details:
        return result
    return SurfaceApproximationDetails(result, error, planes if len(planes) else None, None if convergence_threshold is None else converged, records)
