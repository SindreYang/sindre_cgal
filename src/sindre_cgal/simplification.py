"""使用 CGAL 边折叠简化三角网格。"""

from math import isfinite
from operator import index

import numpy as np

from . import _surface_simplification
from ._mesh_query import _query_mesh_arrays

__all__ = ["simplify_mesh"]

_POLICIES = (
    "lindstrom_turk", "length_midpoint", "qem_plane", "qem_plane_probabilistic",
    "qem_triangle", "qem_triangle_probabilistic", "qem_plane_line",
)


def _count(value, name):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be a positive 32-bit integer")
    try:
        result = index(value)
    except TypeError as exc:
        raise ValueError(f"{name} must be a positive 32-bit integer") from exc
    if not 0 < result <= np.iinfo(np.int32).max:
        raise ValueError(f"{name} must be a positive 32-bit integer")
    return result


def _length(value, name):
    out = float(value)
    if not isfinite(out) or out <= 0:
        raise ValueError(f"{name} must be positive and finite")
    return out


def simplify_mesh(
    mesh, edge_ratio=None, *, target_face_count=None, preserve_boundary=True, feature_edges=None,
    target_edge_count=None, face_ratio=None, max_edge_length=None, strict_stop=False,
    policy="lindstrom_turk", lindstrom_turk_weights=None, normals=None,
    line_weight=None, discontinuity_multiplier=None, relaxed_order=False,
    envelope_distance=None, preserve_normals=True, placement_distance=None,
):
    """按指定停止条件折叠边，返回重新编号的 (vertices, faces)。

    五个停止条件必选一个。edge_ratio、target_face_count 保留旧的“小于或
    等于”合同。strict_stop=True 则走 CGAL 的严格小于边比/面数；
    target_edge_count 与 face_ratio 总是严格小于。max_edge_length 在确定
    下一候选后检查该边的原坐标长度，不承诺把所有短边或长边都处理一遍。

    policy 可选 lindstrom_turk、length_midpoint，以及 qem_plane/qem_triangle、
    对应的 _probabilistic 版本和 qem_plane_line。lindstrom_turk_weights
    为 (体积、边界、形状)，每项 0 至 1；至少一项大于 0。normals、line_weight、
    discontinuity_multiplier 仅用于 qem_plane_line。法向将单位化。
    默认保留边界/feature_edges，限制法向翻转；可选择 relaxed_order 提升调度，
    但不保证同一折叠顺序。envelope_distance 启用原生多面体包络，可与法向
    过滤组合；placement_distance 限制单次候选顶点到原输入曲面的距离，
    不等于整个成品的 Hausdorff 距离保证。长度单位均与输入一致。
    停止前仍可能受既有拓扑和约束而无法达到预算。
    """
    options = (edge_ratio, target_face_count, target_edge_count, face_ratio, max_edge_length)
    selectors = [i for i, value in enumerate(options) if value is not None]
    if len(selectors) != 1:
        raise ValueError("Specify exactly one simplification stop condition")
    kind = selectors[0]
    if strict_stop and kind not in (0, 1):
        raise ValueError("strict_stop is only available with edge_ratio or target_face_count")

    face_budget = -1
    target = options[kind]
    if kind == 1:
        target = face_budget = _count(target, "target_face_count")
    elif kind == 2:
        target = _count(target, "target_edge_count")
    elif kind == 4:
        target = _length(target, "max_edge_length")
    else:
        target = float(target)
        if not isfinite(target) or not 0 < target <= 1:
            if kind == 0:
                raise ValueError("Edge ratio must be in (0, 1]")
            raise ValueError("Face ratio must be in (0, 1]")

    if not isinstance(policy, str) or policy not in _POLICIES:
        raise ValueError("Unknown CGAL simplification policy")
    method = _POLICIES.index(policy)
    if method != 6 and any(x is not None for x in (normals, line_weight, discontinuity_multiplier)):
        raise ValueError("Normals and plane-and-line weights require qem_plane_line")
    if method != 0 and lindstrom_turk_weights is not None:
        raise ValueError("Lindstrom–Turk weights require lindstrom_turk")
    if not preserve_normals and envelope_distance is None:
        raise ValueError("Disabling the normal filter requires envelope_distance")
    v, f = _query_mesh_arrays(mesh)
    edges = np.empty((0, 2), dtype=np.int32) if feature_edges is None else np.asarray(feature_edges)
    if edges.shape == (0,):
        edges = np.empty((0, 2), dtype=np.int32)
    if edges.ndim != 2 or edges.shape[1] != 2 or edges.dtype.kind not in "iu":
        raise ValueError("Expected Kx2 integer feature edge indices")
    if edges.size and (edges.min() < 0 or edges.max() >= len(v) or edges.max() > np.iinfo(np.int32).max):
        raise ValueError("Feature edge index out of range")
    checked_edges = np.asarray(edges, dtype=np.int32, order="C")
    if (kind < 2 and method == 0 and not strict_stop and lindstrom_turk_weights is None
            and not relaxed_order and envelope_distance is None and placement_distance is None):
        return _surface_simplification.simplify(
            v, f, target if kind == 0 else 1.0, bool(preserve_boundary), checked_edges, face_budget,
        )

    stop_mode = (6 if strict_stop else 0) if kind == 0 else (3 if strict_stop else 1) if kind == 1 else (2, 4, 5)[kind-2]
    weights = (0.5, 0.5, 0.) if lindstrom_turk_weights is None else tuple(lindstrom_turk_weights)
    if len(weights) != 3:
        raise ValueError("Expected three Lindstrom–Turk weights")
    n = np.empty((0, 3), dtype=np.float64) if normals is None else np.asarray(normals, dtype=np.float64, order="C")
    if normals is not None and (n.shape != v.shape or not np.isfinite(n).all()):
        raise ValueError("Expected one finite normal per original vertex")
    env = 0. if envelope_distance is None else _length(envelope_distance, "envelope_distance")
    max_move = 0. if placement_distance is None else _length(placement_distance, "placement_distance")
    line = .01 if line_weight is None else _length(line_weight, "line_weight")
    dm = 100. if discontinuity_multiplier is None else float(discontinuity_multiplier)
    return _surface_simplification.simplify_modes(
        v, f, checked_edges, bool(preserve_boundary), stop_mode, float(target), method, tuple(map(float, weights)), n,
        line, dm, 0 if envelope_distance is None else 2 if preserve_normals else 1,
        env, max_move, bool(relaxed_order),
    )
