"""沿用三角网格行号的 2D 参数化、虚拟切缝和外部 UV 检查。"""

from math import isfinite
from operator import index

import numpy as np

from sindre_cgal import _surface_uv  # type: ignore
from sindre_cgal._mesh_query import _query_mesh_arrays
from sindre_cgal.isolation import IsolatedAlgorithmPool


def _selection(value, length, limit, name):
    """校验固定数量的原顶点行号，避免布尔值和整数截断。"""
    ids = np.asarray(value)
    if ids.shape != (length,) or ids.dtype.kind not in "iu" or int(ids.min()) < 0 or int(ids.max()) >= min(limit, 2 ** 31):
        raise ValueError(f"{name} requires {length} original vertex indices")
    if np.unique(ids).size != length:
        raise ValueError(f"{name} requires distinct vertex indices")
    return tuple(map(int, ids))


def parameterize_disk(
    mesh, *, method="mean_value", arap_lambda=None, boundary=None, corners=None, anchors=None,
    arap_iterations=None, arap_tolerance=None, authalic_iterations=None, return_diagnostics=False, timeout=None,
):
    """返回原顶点顺序的 (N,2) UV，只接受已切开的一个拓扑圆盘。

    method 可选 mean_value、tutte、authalic、conformal、lscm、arap、iterative_authalic。
    固定边界方法接受 boundary="circle_arc_length"（默认）、"circle_uniform"、
    "square_arc_length" 或 "square_uniform"。方形可用 corners 指定沿
    边界循环排列的四个不同原顶点（首个固定到原点），弧长/均匀决定边内如何分布。
    自由边界的 lscm 可指定 anchors 两个原顶点来确定平移、旋转与尺度。
    arap 仅在 arap_lambda=0 时接受 anchors，固定其原生初始映射的位置，
    不把它们强制移到 LSCM 的标定坐标。

    arap_lambda 仅用于 arap，0 偏向保角，较大的值突出了形状保持，
    默认 1000。arap_iterations 为正整数（默认 50），arap_tolerance 为
    相对能量变化阈值（默认 1e-6），0 表示只按最大轮数停止。
    iterative_authalic 使用独立的原生迭代等面积法和弧长固定圆边界。
    authalic_iterations 为最大迭代次数（1 至 256，默认 15）。显式
    return_diagnostics=True 返回 (uv, 最佳轮次的零基索引, 归一化面积误差)。
    面积误差为对应三角面的归一化面积之差的绝对值和。该方法独用一次性
    进程；timeout 为执行时限（秒，默认 120），
    不静默回退。其他方法不受该执行方式影响。
    整体镜像可自动统一为正向 UV；局部翻转、退化或显式边界的自交不返回。
    不自动生成切缝、不修改原网格。方形约束可能使原边界三角形退化。
    """
    if method != "arap" and any(value is not None for value in (arap_lambda, arap_iterations, arap_tolerance)):
        raise ValueError("arap_lambda, arap_iterations and arap_tolerance are only available for the arap method")
    if method == "iterative_authalic":
        if (boundary is not None and (not isinstance(boundary, str) or boundary != "circle_arc_length")
                or corners is not None or anchors is not None):
            raise ValueError("Iterative authalic requires the arc-length circle without corners or anchors")
        if isinstance(authalic_iterations, (bool, np.bool_)):
            raise ValueError("authalic_iterations must be an integer between 1 and 256")
        try:
            cap = 15 if authalic_iterations is None else index(authalic_iterations)
        except TypeError as exc:
            raise ValueError("authalic_iterations must be an integer between 1 and 256") from exc
        if not 1 <= cap <= 256:
            raise ValueError("authalic_iterations must be an integer between 1 and 256")
        if not isinstance(return_diagnostics, (bool, np.bool_)):
            raise TypeError("return_diagnostics must be a boolean")
        result = IsolatedAlgorithmPool.run_once(
            "sindre_cgal._surface_uv:_parameterize_iterative_authalic",
            *_query_mesh_arrays(mesh), cap, timeout=120. if timeout is None else timeout,
        )
        return result if return_diagnostics else result[0]
    if authalic_iterations is not None or return_diagnostics or timeout is not None:
        raise ValueError("authalic_iterations, return_diagnostics and timeout require iterative_authalic")
    if boundary is not None and method in ("lscm", "arap"):
        raise ValueError("A fixed boundary is not available for lscm or arap")
    mode = "circle_arc_length" if boundary is None else boundary
    if not isinstance(mode, str) or mode not in ("circle_arc_length", "circle_uniform", "square_arc_length", "square_uniform"):
        raise ValueError("Unknown fixed boundary mode")
    arap_lambda = 1000. if arap_lambda is None else float(arap_lambda)
    arap_tolerance = 1e-6 if arap_tolerance is None else float(arap_tolerance)
    if not isfinite(arap_lambda) or arap_lambda < 0:
        raise ValueError("arap_lambda must be finite and non-negative")
    if not isfinite(arap_tolerance) or arap_tolerance < 0:
        raise ValueError("arap_tolerance must be finite and non-negative")
    if isinstance(arap_iterations, (bool, np.bool_)):
        raise ValueError("arap_iterations must be a positive 32-bit integer")
    try:
        iterations = 50 if arap_iterations is None else index(arap_iterations)
    except TypeError as exc:
        raise ValueError("arap_iterations must be a positive 32-bit integer") from exc
    if not 0 < iterations < 2 ** 31:
        raise ValueError("arap_iterations must be a positive 32-bit integer")

    v, f = _query_mesh_arrays(mesh)
    if corners is not None and not mode.startswith("square_"):
        raise ValueError("corners are only available for a square boundary")
    if anchors is not None and not (method == "lscm" or (method == "arap" and arap_lambda == 0)):
        raise ValueError("anchors require lscm or arap with arap_lambda=0")
    corner_ids = (-1,) * 4 if corners is None else _selection(corners, 4, len(v), "corners")
    anchor_ids = (-1, -1) if anchors is None else _selection(anchors, 2, len(v), "anchors")
    return _surface_uv.parameterize(v, f, method, arap_lambda, mode, corner_ids, anchor_ids, iterations, arap_tolerance)


def parameterize_holed_surface(mesh, outer_boundary_edge, *, boundary="circle_arc_length", corners=None):
    """在不补洞或切割的前提下，为 genus-0 连通曲面计算 Tutte UV。

    outer_boundary_edge 用两个原始顶点行号选择外环，两个方向都允许。
    其余闭合边界保留为内孔，沿用圆形或方形原生边界设置。返回 (N,2) 原顶点
    顺序 UV。全局重叠、边界交叉或畸形孔会报错，不返回不合格的映射。
    """
    if boundary not in ("circle_arc_length", "circle_uniform", "square_arc_length", "square_uniform"):
        raise ValueError("Unknown fixed boundary mode")
    if corners is not None and not boundary.startswith("square_"):
        raise ValueError("corners are only available for a square boundary")
    v, f = _query_mesh_arrays(mesh)
    outer = _selection(outer_boundary_edge, 2, len(v), "outer_boundary_edge")
    corner_ids = (-1,) * 4 if corners is None else _selection(corners, 4, len(v), "corners")
    return _surface_uv.parameterize(
        v, f, "tutte", boundary=boundary, corners=corner_ids, outer_boundary_edge=outer,
    )


def parameterize_virtual_seams(mesh, seam_edges):
    """用原生虚拟接缝和 MVC 得到 (M,3,2) 逐面角 UV，不复制原三维模型。

    seam_edges 是不重复的 (K,2) 原始顶点行号；须指定已有内边，切开后为
    一个圆盘。一个原点可在不同面角收到不同 UV；输出顺序对应原 faces。
    未产生圆盘、缺少坐标或局部翻转时显式报错。
    """
    v, f = _query_mesh_arrays(mesh)
    edges = np.asarray(seam_edges)
    if edges.ndim != 2 or edges.shape[1] != 2 or not len(edges) or edges.dtype.kind not in "iu":
        raise ValueError("Expected nonempty seam_edges with shape (K,2) and integer endpoints")
    if edges.min() < 0 or edges.max() >= min(len(v), 2 ** 31):
        raise ValueError("Seam endpoint index out of range")
    return _surface_uv.parameterize_virtual_seams(v, f, np.asarray(edges, dtype=np.int32, order="C")).reshape(-1, 3, 2)


def _orbifold_rows(rows, limit, name):
    """接收保留顺序且可安全转换成原生索引的非空向量。"""
    ids = np.asarray(rows)
    if ids.ndim != 1 or not ids.size or ids.dtype.kind not in "iu" or int(ids.min()) < 0 or int(ids.max()) >= limit:
        raise ValueError(f"{name} requires a nonempty vector of original vertex indices")
    return np.asarray(ids, dtype=np.int32, order="C")


def get_orbifold_cone_mapping(mesh, cones, seam_path):
    """返回原始面角的切缝扇区行号及原生锥点角色，不求解 UV。

    mesh 是一个非自交、封闭的球面型三角网格。seam_path 用原顶点行号
    指定一条不重复的有序网格边链；3 或 4 个 cones 沿边链排序，第一个和
    最后一个必须是链的两端。
    返回 (corner_sectors, cone_rows)：前者形状 (M,3)，后者每行为
    (原顶点行号, 扇区行号, 角色)，角色 0/1 是起点/终点、2 是内部锥点。
    内部锥点切开后有两行。原三维网格不变。
    """
    v, f = _query_mesh_arrays(mesh)
    limit = min(len(v), 2 ** 31)
    return _surface_uv.get_orbifold_cone_mapping(
        v, f, _orbifold_rows(cones, limit, "cones"), _orbifold_rows(seam_path, limit, "seam_path"),
    )


def get_orbifold_shortest_seam(mesh, cones, *, timeout=120.):
    """依次用 CGAL 的网格边长最短路径连接锥点，返回原顶点行号。

    球面型输入同 get_orbifold_cone_mapping。锥点为 3 或 4 个互异的
    有序顶点。各段相交/重访顶点时失败，请改锥点顺序或传入手动切缝。
    不是连续曲面测地线，也不保证等长候选路径选中哪一条。
    在一次性进程内执行，timeout 以秒为单位。
    """
    v, f = _query_mesh_arrays(mesh)
    ordered = _orbifold_rows(cones, min(len(v), 2 ** 31), "cones")
    if ordered.size not in (3, 4) or np.unique(ordered).size != ordered.size:
        raise ValueError("Orbifold shortest seam requires three or four distinct ordered cones")
    return IsolatedAlgorithmPool.run_once(
        "sindre_cgal._surface_uv:_get_orbifold_shortest_seam", v, f, ordered, timeout=timeout,
    )


def _parameterize_orbifold_auto(v, f, cones, shape, weights):
    """在同一个一次性进程计算最短路径并沿路径执行原生展开。"""
    path = _surface_uv._get_orbifold_shortest_seam(v, f, cones)
    return _surface_uv.parameterize_orbifold(v, f, cones, path, shape, weights)


def parameterize_orbifold(mesh, cones, seam_path, *, shape="square", weights="cotangent", timeout=None):
    """沿切缝做原生 Orbifold Tutte 参数化。

    square、diamond、triangle 需要 3 个锥点；parallelogram 需要 4 个。
    weights 可为 cotangent（默认）或 mean_value。显式传 seam_path=None
    才在一次性进程中求相邻锥点之间的最短路径并展开（timeout 默认 120 秒）。
    返回 (corner_uv, corner_sectors, cone_rows)，UV 形状 (M,3,2)，保持原始
    面和各面内顶点顺序；后两项与 get_orbifold_cone_mapping 一致。
    不接收数值近退化网格。局部折叠、零面积或边界自交时抛异常。
    """
    shapes = {"square": 0, "diamond": 1, "triangle": 2, "parallelogram": 3}
    weight_modes = {"cotangent": 0, "mean_value": 1}
    if not isinstance(shape, str) or shape not in shapes:
        raise ValueError("Unknown Orbifold tile shape")
    if not isinstance(weights, str) or weights not in weight_modes:
        raise ValueError("Unknown Orbifold weight mode")
    v, f = _query_mesh_arrays(mesh)
    limit = min(len(v), 2 ** 31)
    ordered = _orbifold_rows(cones, limit, "cones")
    if seam_path is None:
        if ordered.size != (4 if shape == "parallelogram" else 3) or np.unique(ordered).size != ordered.size:
            raise ValueError("Orbifold shortest seam requires distinct cones matching the tile shape")
        uv, sectors, cone_rows = IsolatedAlgorithmPool.run_once(
            "sindre_cgal.parameterization:_parameterize_orbifold_auto",
            v, f, ordered, shapes[shape], weight_modes[weights], timeout=120. if timeout is None else timeout,
        )
    else:
        if timeout is not None:
            raise ValueError("timeout is only available for automatic seam generation")
        uv, sectors, cone_rows = _surface_uv.parameterize_orbifold(
            v, f, ordered, _orbifold_rows(seam_path, limit, "seam_path"), shapes[shape], weight_modes[weights],
        )
    return uv.reshape(-1, 3, 2), sectors, cone_rows


def is_uv_injective(mesh, uv):
    """检查外部 (N,2) UV 在原三角圆盘上是否全局一一对应。

    退化、局部翻转、边界自交或非相邻面几何重叠返回 False。允许全局镜像，
    不要求原三维曲面没有几何自交。不修改输入坐标。
    """
    return _surface_uv.is_uv_injective(*_query_mesh_arrays(mesh), np.asarray(uv, dtype=np.float64, order="C"))


def postprocess_uv_mvc(mesh, uv):
    """只对已有 (N,2) UV 执行原生 MVC 后处理，不重跑三维参数化。

    输入须是圆盘、UV 边界简单、UV 三角形面积非零。允许局部翻转。
    返回通过全局一一性复检的新 UV；未得到可用结果时抛出 RuntimeError。
    不保证边界上非凸包的点保持原坐标，不改变输入数组。
    """
    return _surface_uv.postprocess_uv_mvc(*_query_mesh_arrays(mesh), np.asarray(uv, dtype=np.float64, order="C"))
