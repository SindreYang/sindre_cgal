from operator import index

import numpy as np
from compas.plugins import plugin

from sindre_cgal import _measure  # type: ignore
from sindre_cgal import _types_std  # type: ignore

from ._mesh_query import _query_mesh_arrays
from .types import VerticesFaces


def mesh_area(mesh: VerticesFaces) -> float:
    """Compute the area of a triangle mesh.

    Parameters
    ----------
    mesh
        The mesh.

    Returns
    -------
    float
        The area of the mesh.

    """
    V, F = mesh
    V = np.asarray(V, dtype=np.float64, order="C")
    F = np.asarray(F, dtype=np.int32, order="C")
    return _measure.area(V, F)


@plugin(category="trimesh", pluggable_name="trimesh_volume")
def mesh_volume(mesh: VerticesFaces) -> float:
    """Compute the volume of a closed triangle mesh.

    Parameters
    ----------
    mesh
        The mesh.

    Returns
    -------
    float
        The volume of the mesh.

    Examples
    --------
    >>> from compas.geometry import Box
    >>> from sindre_cgal.measure import mesh_volume

    >>> box = Box(1)
    >>> mesh = box.to_vertices_and_faces(triangulated=True)

    >>> mesh_volume(mesh)
    1.0

    """
    V, F = mesh
    V = np.asarray(V, dtype=np.float64, order="C")
    F = np.asarray(F, dtype=np.int32, order="C")
    return _measure.volume(V, F)


def mesh_centroid(mesh: VerticesFaces) -> list[float]:
    """Compute the centroid of a the volume of a closed triangle mesh.

    Parameters
    ----------
    mesh
        The mesh.

    Returns
    -------
    list[float]
        The centroid of the mesh.

    """
    V, F = mesh
    V = np.asarray(V, dtype=np.float64, order="C")
    F = np.asarray(F, dtype=np.int32, order="C")
    vector_of_double: _types_std.VectorDouble = _measure.centroid(V, F)
    return list(vector_of_double)


def get_face_areas(mesh: VerticesFaces, *, squared=False) -> np.ndarray:
    """按原面顺序返回面积；squared=True 直接计算原生面积平方。"""
    v, f = _query_mesh_arrays(mesh)
    if squared:
        return _measure.squared_face_areas(v, f)
    return _measure.face_areas(v, f).reshape(-1)


def get_mesh_normals(mesh: VerticesFaces, *, polygons=False) -> tuple[np.ndarray, np.ndarray]:
    """按原面/点顺序返回法线；polygons=True 接受有向的简单平面多边形。"""
    if not polygons:
        return _measure.normals(*_query_mesh_arrays(mesh))
    vertices, faces = mesh
    v = np.asarray(vertices, dtype=np.float64, order="C")
    if v.ndim != 2 or v.shape[1] != 3 or not np.isfinite(v).all():
        raise ValueError("Expected finite (N,3) vertices")
    offsets, blocks = [0], []
    limit = np.iinfo(np.int32).max
    for face in faces:
        ids = np.asarray(face)
        if (ids.ndim != 1 or len(ids) < 3 or ids.dtype.kind not in "iu" or
                int(ids.min()) < 0 or int(ids.max()) >= min(len(v), limit + 1)):
            raise ValueError("Expected at least three valid integer polygon vertex rows per face")
        total = offsets[-1] + len(ids)
        if total > limit:
            raise ValueError("Polygon faces exceed 32-bit index capacity")
        offsets.append(total)
        blocks.append(np.asarray(ids, dtype=np.int32))
    corners = np.concatenate(blocks) if blocks else np.empty(0, dtype=np.int32)
    return _measure.polygon_normals(v, np.asarray(offsets, dtype=np.int32), corners)


def get_sharp_edges(mesh: VerticesFaces, angle: float, *, include_boundary: bool = False) -> np.ndarray:
    """按二面折角（度）提取锐边，返回原顶点索引对。"""
    return _measure.sharp_edges(*_query_mesh_arrays(mesh), float(angle), include_boundary)


def get_face_component_ids(mesh: VerticesFaces, *, constrained_edges=None, sharp_angle=None) -> np.ndarray:
    """逐面返回连通分量。可把指定已有边或超过二面角阈值的锐边视为阻断。"""
    v, f = _query_mesh_arrays(mesh)
    if constrained_edges is None and sharp_angle is None:
        return _measure.component_ids(v, f).reshape(-1)
    e = _measure_edges([] if constrained_edges is None else constrained_edges, len(v))
    return _measure.constrained_components(v, f, e, _sharp_threshold(sharp_angle))


def _measure_edges(value, vertex_count):
    """在转为 int32 前校验原顶点对。"""
    e = np.asarray(value)
    if e.shape == (0,):
        e = np.empty((0, 2), dtype=np.int32)
    if (e.ndim != 2 or e.shape[1] != 2 or e.dtype.kind not in "iu" or
            (e.size and (int(e.min()) < 0 or int(e.max()) >= min(vertex_count, 2 ** 31)))):
        raise ValueError("Expected (K,2) integer edge vertex rows")
    return np.asarray(e, dtype=np.int32, order="C")


def get_edge_lengths(mesh: VerticesFaces, edges, *, squared=False):
    """按输入顶点对顺序返回原生边长或边长平方，边必须已存在。"""
    v, f = _query_mesh_arrays(mesh)
    return _measure.edge_lengths(v, f, _measure_edges(edges, len(v)), squared)


def get_boundary_length(mesh: VerticesFaces, edge):
    """从一个无向边界边的两端顶点行号查所在环的周长。"""
    v, f = _query_mesh_arrays(mesh)
    e = _measure_edges(np.asarray(edge)[None, ...], len(v))
    a, b = map(int, e[0])
    return _measure.boundary_length(v, f, a, b)


def get_longest_boundary(mesh: VerticesFaces):
    """返回 (周长, 代表有向边界半边的两端行号)；无边界返回 (0, None)。"""
    length, edge = _measure.longest_boundary(*_query_mesh_arrays(mesh))
    return length, edge if len(edge) else None


def get_face_aspect_ratios(mesh: VerticesFaces):
    """按原面顺序返回 CGAL 的最长边与最短高之比。"""
    return _measure.face_aspects(*_query_mesh_arrays(mesh))


def get_matching_faces(mesh, other_mesh):
    """按顶点位置和相同绕序匹配面，返回 (配对, 左侧独有, 右侧独有) 原面行。"""
    return _measure.match_faces(*_query_mesh_arrays(mesh), *_query_mesh_arrays(other_mesh))


def get_vertex_angle_sums(mesh: VerticesFaces):
    """以度为单位返回原顶点的相邻面顶角和；孤立点为 0。"""
    return _measure.vertex_measure(*_query_mesh_arrays(mesh), 0)


def get_discrete_vertex_curvatures(mesh: VerticesFaces, *, method="gaussian"):
    """按原顶点返回 CGAL 原生离散高斯曲率或平均曲率大小，边界/孤立点为 NaN。"""
    methods = {"gaussian": 1, "mean": 2}
    if not isinstance(method, str) or method not in methods:
        raise ValueError("method must be gaussian or mean")
    return _measure.vertex_measure(*_query_mesh_arrays(mesh), methods[method])


def _sharp_threshold(angle):
    if angle is None:
        return -1.
    n = np.asarray(angle)
    if n.ndim != 0 or n.dtype.kind not in "iuf" or not np.isfinite(n) or not 0 <= n <= 180:
        raise ValueError("sharp_angle must be between 0 and 180 degrees")
    return float(n)


def _component_ids(values, what):
    result = np.asarray(values)
    if result.shape == (0,):
        return np.empty(0, dtype=np.int32)
    if (result.ndim != 1 or result.dtype.kind not in "iu" or
            int(result.min()) < 0 or int(result.max()) >= 2 ** 31):
        raise ValueError(f"{what} must be non-negative 32-bit integer rows")
    return np.asarray(result, dtype=np.int32, order="C")


def filter_mesh_components(
    mesh, *, components=None, seed_faces=None, keep_largest=None, min_size=None,
    invert=False, constrained_edges=None, sharp_angle=None, face_weights=None, dry_run=False,
):
    """筛选连通分量，返回 ((顶点, 面), 原顶点行号, 原面行号)。

    四个筛选条件必选其一：分量编号、原始种子面、规模最大的 K 组、最小规模。
    invert 只用于前两种条件。局部锐边阈值/指定边与 get_face_component_ids
    一致。默认规模为面数；排序或阈值筛选可给每个面的非负权重。
    dry_run=True 只返回将删除的原面行号，不做拓扑修改。并列规模不保证
    选中哪一组；重叠的非流形输出不生成，全部输入数组保持不变。
    """
    options = (components, seed_faces, keep_largest, min_size)
    supplied = [i for i, x in enumerate(options) if x is not None]
    if len(supplied) != 1:
        raise ValueError("Choose exactly one component selection")
    mode = supplied[0]
    v, f = _query_mesh_arrays(mesh)
    e = _measure_edges([] if constrained_edges is None else constrained_edges, len(v))
    ids = _component_ids(options[mode], "selection") if mode < 2 else np.empty(0, dtype=np.int32)
    k, threshold = 0, 0.
    if mode == 2:
        if isinstance(keep_largest, (bool, np.bool_)):
            raise ValueError("keep_largest must be a non-negative 32-bit integer")
        try:
            k = index(keep_largest)
        except TypeError as exc:
            raise ValueError("keep_largest must be a non-negative 32-bit integer") from exc
        if not 0 <= k < 2 ** 31:
            raise ValueError("keep_largest must be a non-negative 32-bit integer")
    if mode == 3:
        scalar = np.asarray(min_size)
        if scalar.ndim != 0 or scalar.dtype.kind not in "iuf":
            raise ValueError("min_size must be a non-negative finite scalar")
        threshold = float(scalar)
    weights = np.empty(0, dtype=np.float64)
    if face_weights is not None:
        data = np.asarray(face_weights)
        if mode < 2 or data.dtype.kind not in "iuf" or data.shape != (len(f),):
            raise ValueError("face_weights require one numeric weight per original face and a size selector")
        weights = np.asarray(data, dtype=np.float64, order="C")
    out_v, out_f, vertex_rows, face_rows, removed = _measure.filter_components(
        v, f, e, _sharp_threshold(sharp_angle), ids, mode, invert, k, threshold, weights, dry_run,
    )
    if dry_run:
        return removed
    return (out_v, out_f), vertex_rows, face_rows


def get_feature_incident_patches(mesh, face_patch_ids, feature_edges):
    """用特征边判定特征顶点，返回每个原顶点的相邻片号（CSR offsets、值）。"""
    v, f = _query_mesh_arrays(mesh)
    return _measure.incident_feature_patches(
        v, f, _component_ids(face_patch_ids, "face_patch_ids"), _measure_edges(feature_edges, len(v)),
    )


def split_mesh_face_patches(mesh, face_patch_ids):
    """按外部逐面标签拆分 mesh，保留 0 到最大标签间的空片位置。"""
    v, f = _query_mesh_arrays(mesh)
    return _measure.split_face_patches(v, f, _component_ids(face_patch_ids, "face_patch_ids"))
