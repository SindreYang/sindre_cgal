"""显式 PMP 修复模式和诊断结果，不替换既有默认接口。"""

import numpy as np

from sindre_cgal import _repair  # type: ignore
from sindre_cgal._mesh_query import _query_mesh_arrays

_INDEX_MAX = np.iinfo(np.int32).max
_POLYGON_ERASE = {"keep_one": 0, "erase_all": 1, "keep_one_if_odd": 2}
_VOLUME_STATUS = np.array(("valid", "self_intersection", "volume_intersection", "incompatible_orientation"))


def _ids(values, limit, name, *, columns=None):
    rows = np.asarray(values)
    if rows.shape == (0,) and columns is not None:
        return np.empty((0, columns), dtype=np.int32)
    correct_shape = rows.ndim == 1 if columns is None else rows.ndim == 2 and rows.shape[1] == columns
    if not correct_shape or (rows.size and rows.dtype.kind not in "iu"):
        raise ValueError(f"{name} must be an integer {'vector' if columns is None else 'matrix'}")
    if rows.size and (rows.min() < 0 or rows.max() >= limit or rows.max() > _INDEX_MAX):
        raise ValueError(f"{name} index out of range")
    return np.asarray(rows, dtype=np.int32, order="C")


def _one_id(value, limit, name):
    row = np.asarray(value)
    if row.ndim != 0 or row.dtype.kind not in "iu":
        raise ValueError(f"{name} must be one integer")
    return int(_ids(row.reshape(1), limit, name)[0])


def clean_polygon_soup(vertices, polygons, *, require_same_orientation=True, duplicate_policy="keep_one"):
    """合并精确重合点、清理退化/重复多边形与孤立点。

    polygons 接受可变度数的整数面列表，返回 (新顶点, 各多边形索引数组)。
    duplicate_policy 可选 keep_one / erase_all / keep_one_if_odd；
    默认只将朝向相同的重合多边形视为重复。不会三角化或补洞。
    """
    if not isinstance(duplicate_policy, str) or duplicate_policy not in _POLYGON_ERASE:
        raise ValueError("duplicate_policy must be keep_one, erase_all or keep_one_if_odd")
    v, _ = _query_mesh_arrays((vertices, []))
    packed = []
    offsets = [0]
    for polygon in polygons:
        row = _ids(polygon, len(v), "polygon")
        if len(row) < 3 or offsets[-1] + len(row) > _INDEX_MAX:
            raise ValueError("Expected at least three polygon corners within int32 indexing")
        offsets.append(offsets[-1] + len(row))
        packed.append(row)
    ids = np.concatenate(packed) if packed else np.empty(0, dtype=np.int32)
    return _repair.clean_polygon_soup(v, np.asarray(offsets, dtype=np.int32), ids, require_same_orientation, _POLYGON_ERASE[duplicate_policy])


def orient_triangle_soup_with_duplication(vertices, faces):
    """定向三角面汤，允许复制非流形连接处；返回新顶点、面与逐点来源。

    保持原面行与源顶点集合，不保证源绕序、水密、无几何自交或真实朝外。
    """
    return _repair.orient_soup_with_duplication(*_query_mesh_arrays((vertices, faces)))


def orient_triangle_soup_from_reference(vertices, faces, reference_vertices, reference_faces, *, reference_is_mesh=False):
    """用最近非退化参考三角形定向每个目标面，返回同一行顺序的面索引。

    reference_is_mesh=True 要求参考能组成一致绕序的三角网格；默认参考为面汤。
    不改变点坐标或填充孔洞，邻近两个参考三角形的选择沿用 CGAL。
    """
    v, f = _query_mesh_arrays((vertices, faces))
    rv, rf = _query_mesh_arrays((reference_vertices, reference_faces))
    return _repair.orient_soup_with_reference(v, f, rv, rf, reference_is_mesh)


def stitch_mesh_borders(vertices, faces, *, boundary_edge=None, per_component=False):
    """自动缝合端点坐标精确反向匹配的边，返回 (顶点, 面, 缝合边对数)。

    None 搜索全部边界环；给出一对无向端点时只处理包含该边的一个环。
    per_component=True 禁止全网格模式跨连通分量缝合。结果可能重新编号，
    不保证水密或没有几何自交；旧显式半边对接口不变。
    """
    v, f = _query_mesh_arrays((vertices, faces))
    selected = _ids([] if boundary_edge is None else boundary_edge, len(v), "boundary_edge")
    if boundary_edge is not None and len(selected) != 2:
        raise ValueError("boundary_edge requires two endpoints")
    return _repair.stitch_borders_auto(v, f, selected, per_component)


def repair_exact_degenerate_faces(vertices, faces, *, face_indices=None, edge_indices=None):
    """调用原生精确退化修复，返回 (顶点, 三角面, 原生是否完成)。

    None/None 修复全网格退化面；face_indices 为候选面行，edge_indices 为
    形如 (K, 2) 的候选边端点，两种选区互斥。坐标完全重合或精确共线才
    视为退化。被修复区域的邻接拓扑可改变，输出可能重排。True 不代表水密。
    """
    if face_indices is not None and edge_indices is not None:
        raise ValueError("face_indices and edge_indices are mutually exclusive")
    v, f = _query_mesh_arrays((vertices, faces))
    rows = _ids([] if face_indices is None else face_indices, len(f), "face_indices")
    edges = _ids([] if edge_indices is None else edge_indices, len(v), "edge_indices", columns=2)
    mode = 2 if edge_indices is not None else 1 if face_indices is not None else 0
    return _repair.repair_exact_degenerate(v, f, rows, edges, mode)


def get_nonmanifold_halfedges(vertices, faces):
    """返回非流形顶点各原生伞面代表入半边的 (源, 目标, 面) 行。

    第三列 -1 表示边界半边。夹缝可能只报告一个代表，不表示按边界扇区分组。
    """
    return _repair.nonmanifold_vertices(*_query_mesh_arrays((vertices, faces)))


def is_nonmanifold_vertex(vertices, faces, vertex):
    """判断原始顶点行是否为非流形顶点；孤立顶点返回 False。"""
    v, f = _query_mesh_arrays((vertices, faces))
    return _repair.nonmanifold_vertex(v, f, _one_id(vertex, len(v), "vertex"))


def duplicate_nonmanifold_vertices(vertices, faces, *, constrained_vertices=None, return_details=False):
    """拆开非流形伞面，保持面行、源绕序及原坐标，默认返回 (顶点, 面)。

    return_details=True 追加 (逐顶点来源, 原点及复制组, 布尔约束标记)。
    constrained_vertices 是追加的初始约束行；复制时原点与复制点均标记，
    标记供后续算法使用，不限制本次拆分。不会消除几何自交。
    """
    v, f = _query_mesh_arrays((vertices, faces))
    locked = _ids([] if constrained_vertices is None else constrained_vertices, len(v), "constrained_vertices")
    points, triangles, origins, groups, markers = _repair.duplicate_nonmanifold_vertices(v, f, locked)
    if return_details:
        return points, triangles, origins, groups, markers.astype(bool)
    return points, triangles


def orient_mesh_shells(vertices, faces, *, outward=True, nested=False):
    """返回新面索引，不改原始顶点或面行；要求闭合、流形且无自交。

    默认各壳独立朝外，outward=False 命令整体向内。nested=True 时遵从
    包含关系，相邻嵌套层方向交替，outward 控制最外层朝向。
    """
    return _repair.orient_mesh_shells(*_query_mesh_arrays((vertices, faces)), outward, nested)


def get_mesh_shell_orientations(vertices, faces):
    """返回 (逐面壳 ID, 各闭壳是否朝外)；不是体域有效性判定。"""
    labels, flags = _repair.get_mesh_shell_orientations(*_query_mesh_arrays((vertices, faces)))
    return labels, flags.astype(bool)


def reverse_selected_mesh_faces(vertices, faces, face_indices):
    """仅反转包含完整连通分量的面选区，返回保持行号的三角面。"""
    v, f = _query_mesh_arrays((vertices, faces))
    return _repair.reverse_selected_mesh_faces(v, f, _ids(face_indices, len(f), "face_indices"))


def merge_reversible_mesh_components(vertices, faces, *, max_faces=0):
    """反转方向可兼容的独立分量并缝合，返回新 (顶点, 三角面)。

    max_faces 限制可被反向分量的面数，0 不限；端点精确匹配，不使用容差。
    """
    v, f = _query_mesh_arrays((vertices, faces))
    return _repair.merge_reversible_components(v, f, _one_id(max_faces, int(_INDEX_MAX) + 1, "max_faces"))


def get_volume_components(vertices, faces, *, respect_orientation=True, check_intersections=False):
    """返回闭合三角网格的 CGAL 体域分类与诊断字典，不改变输入。

    face_volume_ids 和 face_shell_ids 对应输入面行；shell_volume_ids、
    nesting_levels 和 parents 以壳 ID 为索引。respect_orientation=False
    忽略朝向，不返回方向向量。volume_status 对应体域 ID；shell_pairs
    是互交壳 ID 对。允许单壳自交或两个互交壳的显式诊断；更复杂的组合
    或无法安全分类的错误嵌套会拒绝，不能据此认定结果水密或可制造。
    """
    v, f = _query_mesh_arrays((vertices, faces))
    rows, shells, volumes, levels, parents, flags, status, pairs = _repair.volume_components(v, f, respect_orientation, check_intersections)
    if np.any(status < 0) or np.any(status >= len(_VOLUME_STATUS)):
        raise RuntimeError("Unknown CGAL volume status")
    return {
        "face_volume_ids": rows,
        "face_shell_ids": shells,
        "shell_volume_ids": volumes,
        "nesting_levels": levels,
        "parents": parents,
        "is_outward": flags.astype(bool) if respect_orientation and flags.size else None,
        "volume_status": _VOLUME_STATUS[status],
        "shell_pairs": pairs,
    }
