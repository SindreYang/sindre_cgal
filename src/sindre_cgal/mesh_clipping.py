"""三角网格的精确平面裁剪与细化。"""
import numpy as np


def clip_mesh_plane(mesh, plane, *, keep="negative", cap=False, keep_coplanar=True,
                    allow_self_intersections=False, convex=False, polygonal=False):
    """裁剪三角网格到 ax+by+cz+d 的指定一侧，返回 (vertices, faces)。

    plane 为 [a,b,c,d]；cap=True 要求输入已封闭且能围成实体，并封闭
    截口。默认保留负侧与共面部分。表面裁剪可设 keep_coplanar=False
    去除与平面共面的部分；该选项不能与实体封口并用。内部使用精确构造，
    不修改输入网格。convex=True 在验证封闭凸体后走原生专用路径；
    allow_self_intersections=True 只用于不封口的表面。polygonal=True
    返回 (points, offsets, corners)，相邻 offsets 区间是一张面，保留原生多边形。
    """
    from sindre_cgal import _mesh_plane_clip
    from sindre_cgal._mesh_query import _query_mesh_arrays

    if keep not in ("negative", "positive"):
        raise ValueError("keep must be negative or positive")
    if cap and not keep_coplanar:
        raise ValueError("keep_coplanar=False requires cap=False")
    coeff = np.asarray(plane, dtype=np.float64)
    if coeff.shape != (4,):
        raise ValueError("Expected four plane coefficients")
    v, f = _query_mesh_arrays(mesh)
    if allow_self_intersections or convex or polygonal:
        from sindre_cgal import _mesh_surface_cut

        result = _mesh_surface_cut.plane_cut(
            v, f, coeff.reshape(1, 4), keep == "positive", False, cap, keep_coplanar,
            allow_self_intersections, convex, polygonal,
        )
        return result if polygonal else _cut_triangles(result)
    return _mesh_plane_clip.clip(v, f, coeff.reshape(1, 4), cap, keep == "positive", keep_coplanar)



def refine_mesh_plane(mesh, plane):
    """沿平面细化三角网格，返回 (vertices, faces)，保留平面两侧。

    plane 为 [a, b, c, d]。在相交处插入共用顶点和边，不切开、不封口，
    不修改输入。不保留孤立顶点；输出坐标为 float64、索引为 int32。
    输入须为无自交的流形三角网格，可开放或闭合。
    """
    from sindre_cgal import _mesh_plane_clip
    from sindre_cgal._mesh_query import _query_mesh_arrays

    coeff = np.asarray(plane, dtype=np.float64)
    if coeff.shape != (4,):
        raise ValueError("Expected four plane coefficients")
    v, f = _query_mesh_arrays(mesh)
    return _mesh_plane_clip.refine(v, f, coeff.reshape(1, 4))


def _cut_triangles(native):
    points, offsets, corners=native
    if not (np.diff(offsets)==3).all():
        raise RuntimeError("Expected triangles; use polygonal=True for polygon output")
    return points, corners.reshape(-1, 3)


def clip_mesh_cutter(mesh, cutter, *, cap=False, keep_coplanar=True, read_only_cutter=False,
                     allow_self_intersections=False):
    """保留定向裁剪体内部的三角网格；反向裁剪体保留补侧。

    裁剪器必须是无自交的封闭定向体。cap=True 要求被裁网格也已闭合。
    read_only_cutter 采用原生单边细化，不支持封口；只有此路径可显式
    允许被裁表面自交。keep_coplanar=False 去掉重合表面。数组不就地修改。
    """
    from sindre_cgal import _mesh_surface_cut
    from sindre_cgal._mesh_query import _query_mesh_arrays

    return _cut_triangles(_mesh_surface_cut.mesh_cut(
        *_query_mesh_arrays(mesh), *_query_mesh_arrays(cutter), False, cap, keep_coplanar,
        read_only_cutter, allow_self_intersections,
    ))


def clip_mesh_box(mesh, bounds, *, cap=False, keep_coplanar=True):
    """保留盒内的三角表面。bounds 是 (min_xyz, max_xyz)，坐标严格有序。"""
    from sindre_cgal import _mesh_surface_cut
    from sindre_cgal._mesh_query import _query_mesh_arrays

    return _cut_triangles(_mesh_surface_cut.box_cut(
        *_query_mesh_arrays(mesh), np.asarray(bounds, dtype=np.float64), False, cap, keep_coplanar,
    ))


def split_mesh_cutter(mesh, cutter, *, read_only_cutter=False):
    """沿三角裁剪器切开，复制接缝、保留两侧，不封口。两份输入均不改写。"""
    from sindre_cgal import _mesh_surface_cut
    from sindre_cgal._mesh_query import _query_mesh_arrays

    return _cut_triangles(_mesh_surface_cut.mesh_cut(
        *_query_mesh_arrays(mesh), *_query_mesh_arrays(cutter), True, False, True,
        read_only_cutter, False,
    ))


def split_mesh_box(mesh, bounds):
    """沿盒边界切开三角网格，复制接缝，不丢弃盒内或外部。"""
    from sindre_cgal import _mesh_surface_cut
    from sindre_cgal._mesh_query import _query_mesh_arrays

    return _cut_triangles(_mesh_surface_cut.box_cut(
        *_query_mesh_arrays(mesh), np.asarray(bounds, dtype=np.float64), True, False, True,
    ))


def split_mesh_plane(mesh, plane, *, polygonal=False):
    """沿平面切开，不封口。支持返回原生多边形 (points, offsets, corners)。"""
    from sindre_cgal import _mesh_surface_cut
    from sindre_cgal._mesh_query import _query_mesh_arrays

    coeff=np.asarray(plane, dtype=np.float64)
    if coeff.shape!=(4,):
        raise ValueError("Expected four plane coefficients")
    result=_mesh_surface_cut.plane_cut(
        *_query_mesh_arrays(mesh), coeff.reshape(1,4), False, True, False, True, False, False, polygonal,
    )
    return result if polygonal else _cut_triangles(result)


def refine_mesh_isovalue(mesh, values, level):
    """按每个输入顶点的标量值细化三角网格。

    返回 (vertices, faces, values, constrained_edges)。新顶点的标量值
    等于 level；受限边记录等值线及原生共值边。不切开或封口。
    """
    from sindre_cgal import _mesh_isovalue
    from sindre_cgal._mesh_query import _query_mesh_arrays

    levels=np.asarray(values,dtype=np.float64)
    if levels.ndim!=1:
        raise ValueError("Expected a one-dimensional scalar field")
    return _mesh_isovalue.refine(*_query_mesh_arrays(mesh), levels, float(level))
