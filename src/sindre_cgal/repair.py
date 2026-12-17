"""稳定 CGAL 三角面集合检测及精确切分接口。"""
import numpy as np

from sindre_cgal import _repair  # type: ignore
from sindre_cgal._repair_modes import clean_polygon_soup as clean_polygon_soup
from sindre_cgal._repair_modes import duplicate_nonmanifold_vertices as duplicate_nonmanifold_vertices
from sindre_cgal._repair_modes import get_mesh_shell_orientations as get_mesh_shell_orientations
from sindre_cgal._repair_modes import get_nonmanifold_halfedges as get_nonmanifold_halfedges
from sindre_cgal._repair_modes import get_volume_components as get_volume_components
from sindre_cgal._repair_modes import is_nonmanifold_vertex as is_nonmanifold_vertex
from sindre_cgal._repair_modes import merge_reversible_mesh_components as merge_reversible_mesh_components
from sindre_cgal._repair_modes import orient_mesh_shells as orient_mesh_shells
from sindre_cgal._repair_modes import orient_triangle_soup_from_reference as orient_triangle_soup_from_reference
from sindre_cgal._repair_modes import orient_triangle_soup_with_duplication as orient_triangle_soup_with_duplication
from sindre_cgal._repair_modes import repair_exact_degenerate_faces as repair_exact_degenerate_faces
from sindre_cgal._repair_modes import reverse_selected_mesh_faces as reverse_selected_mesh_faces
from sindre_cgal._repair_modes import stitch_mesh_borders as stitch_mesh_borders


def _validate(vertices, faces):
    """转换 NumPy 输入，拒绝无效索引及非有限坐标。"""
    v = np.asarray(vertices, dtype=np.float64, order="C")
    f = np.asarray(faces)
    if v.ndim != 2 or v.shape[1] != 3 or not np.isfinite(v).all():
        raise ValueError("vertices must be finite with shape (N, 3)")
    if f.ndim != 2 or f.shape[1] != 3 or f.dtype.kind not in "iu":
        raise ValueError("faces must contain integer indices with shape (M, 3)")
    if len(v) > np.iinfo(np.int32).max or len(f) > np.iinfo(np.int32).max:
        raise ValueError("mesh exceeds int32 indexing")
    if f.size and (f.min() < 0 or f.max() >= len(v)):
        raise ValueError("face index out of bounds")
    return v, np.asarray(f, dtype=np.int32, order="C")


def get_self_intersections(vertices, faces):
    """返回 (K, 2) 原始面索引，退化面按 CGAL 约定为 (i,i)。"""
    return _repair.get_self_intersections(*_validate(vertices, faces))


def has_self_intersections(vertices, faces):
    """判断三角面集合是否存在自相交或退化面。"""
    return _repair.has_self_intersections(*_validate(vertices, faces))


def autorefine(vertices, faces, *, iterations=5, grid_size=23, snap=True):
    """精确切分并迭代舍入；失败抛异常，不保证输出水密或流形。

    snap=False 开启原生不舍入切分，保留原顶点前缀。无法转换为无自交的
    float64 输出时明确失败；不舍入时不接受改用其他舍入网格或迭代数。
    """
    v, f = _validate(vertices, faces)
    if not isinstance(snap,(bool, np.bool_)):
        raise TypeError("snap must be a boolean")
    if not snap:
        from sindre_cgal import _mesh_autorefine_raw

        if iterations!=5 or grid_size!=23:
            raise ValueError("iterations and grid_size only apply when snap=True")
        return _mesh_autorefine_raw.refine(v,f)
    return _repair.autorefine(v, f, iterations, grid_size)


def alpha_wrap(vertices, faces, *, alpha, offset):
    """重建无自相交水密外壳，允许改变原始拓扑、边界及表面位置。

    alpha 与 offset 使用模型坐标单位，均必须为正有限值。
    """
    from sindre_cgal import _alpha_wrap  # type: ignore

    v, f = _validate(vertices, faces)
    return _alpha_wrap.alpha_wrap(v, f, alpha, offset)


def alpha_wrap_points(points, *, alpha, offset):
    """包裹非空 (N, 3) 点集，返回无自相交的水密三角网格。

    alpha 与 offset 是正有限长度，使用输入点集坐标单位。输出为新外壳，
    不是原点集的拓扑重建保证，也不会修改输入。
    """
    from sindre_cgal import _alpha_wrap  # type: ignore

    v = np.asarray(points, dtype=np.float64, order="C")
    if v.ndim != 2 or v.shape[1] != 3 or not len(v) or not np.isfinite(v).all():
        raise ValueError("points must be finite with nonempty shape (N, 3)")
    return _alpha_wrap.alpha_wrap_points(v, alpha, offset)


def clean_triangle_soup(vertices, faces, *, require_same_orientation=True):
    """合并坐标完全一致的顶点，移除退化面、重复面及孤立点。

    默认只把同朝向的重合三角面视为重复；显式关闭可合并反向面。
    输出为新数组，索引可能重排；不做补洞、焊接近邻点或自相交修复。
    """
    from sindre_cgal import _soup_cleanup  # type: ignore

    return _soup_cleanup.clean_triangle_soup(*_validate(vertices, faces), require_same_orientation)


def orient_triangle_soup(vertices, faces):
    """返回绕序一致的面索引，不改顶点或输入数组。

    不判断封闭外壳是否朝外。非流形几何等情况若必须复制顶点，抛出异常。
    """
    from sindre_cgal import _soup_cleanup  # type: ignore

    return _soup_cleanup.orient_triangle_soup(*_validate(vertices, faces))


def detach_nonmanifold_triangle_soup(vertices, faces):
    """复制非流形顶点，返回新顶点、三角面及逐顶点来源索引。

    保留输入顶点（含未引用顶点）、面行和绕序；不会合并同坐标顶点。
    CGAL 也可能拆开共边方向相同的两个面，不会自动翻面。输出
    `source_vertex[out_faces]` 与输入面完全相同，`vertices[source_vertex]`
    对应输出坐标。不同输出索引可具有相同坐标；不修复几何自交，
    也不保证水密。允许空面，拒绝退化面；输入数组保持不变。
    """
    from sindre_cgal import _soup_cleanup  # type: ignore

    return _soup_cleanup.detach_nonmanifold_triangle_soup(*_validate(vertices, faces))


def has_volume_boundary(vertices, faces):
    """判断现有绕序是否围成有效的 CGAL 体域，不修改输入。

    输入为 (N, 3) 坐标和 (M, 3) 整数面索引。要求非空、封闭、
    无退化、自相交、孤立点或非流形的三角网格；否则抛出 ValueError。
    对满足输入要求但壳体相对绕序无效的网格返回 False；整体朝内仍
    可能围成无界体域，因此 True 不意味着有限实体。
    """
    from sindre_cgal import _mesh_volume  # type: ignore

    return _mesh_volume.has_volume_boundary(*_validate(vertices, faces))


def repair_almost_degenerate_faces(
    vertices, faces, *, face_indices=None, cap_threshold=-0.939692621,
    needle_threshold=4.0, collapse_length_threshold=0.0,
    flip_triangle_height_threshold=0.0,
):
    """按 CGAL 的帽形和针形规则修复接近退化的三角面。

    需要一致绕序的流形三角面，可含边界；不接受精确退化面。不修改输入。
    face_indices 为调用前的面行索引，仅指定初始候选，邻面可能一起修改。
    None 修复全网格；空选区不修改。长度和高度阈值为模型单位，0 表示不限。
    cap_threshold 是角度余弦，needle_threshold 是最长边与最短边之比。
    返回 (顶点, 三角面, 是否完成)。False 保留已做的修复；True 不代表
    网格已经水密、无自相交或通过几何有效性检查。输出索引可能重排。
    """
    v, f = _validate(vertices, faces)
    ids = np.empty((0, 1), dtype=np.int32)
    if face_indices is not None:
        selection = np.asarray(face_indices)
        if selection.ndim != 1 or (selection.dtype.kind not in "iu" and selection.size):
            raise ValueError("face_indices must be a one-dimensional integer array")
        if selection.size and (selection.min() < 0 or selection.max() >= len(f)):
            raise ValueError("face index out of bounds")
        ids = np.asarray(selection, dtype=np.int32).reshape(-1, 1)
    return _repair.repair_almost_degenerate_faces(
        v, f, ids, face_indices is None, cap_threshold, needle_threshold,
        collapse_length_threshold, flip_triangle_height_threshold,
    )


def stitch_mesh_border_pairs(vertices, faces, pairs):
    """仅缝合显式给出的边界半边对，返回 (顶点, 三角面, 实际缝合对数)。

    pairs 是形状 (N, 2, 2) 的原始顶点行号：每条边沿有向边界方向，
    双方端点坐标必须严格反向相等，不按容差找边。初版要求所有端点行
    互不重叠；不处理连续多边接缝。不修改输入，输出行号可能压缩重排。
    不保证结果水密或没有几何自相交。
    """
    v, f = _validate(vertices, faces)
    edge_pairs = np.asarray(pairs)
    if edge_pairs.ndim != 3 or edge_pairs.shape[1:] != (2, 2) or edge_pairs.dtype.kind not in "iu":
        raise ValueError("pairs must be an (N, 2, 2) integer array")
    if edge_pairs.size and (edge_pairs.min() < 0 or edge_pairs.max() >= len(v)
                            or edge_pairs.max() > np.iinfo(np.int32).max):
        raise ValueError("border endpoint index out of bounds")
    return _repair.stitch_mesh_border_pairs(v, f, np.asarray(edge_pairs, dtype=np.int32).reshape(-1, 4))
