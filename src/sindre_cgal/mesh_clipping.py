"""三角网格的精确半空间裁剪。"""
import numpy as np


def clip_mesh_plane(mesh, plane, *, keep="negative", cap=False, keep_coplanar=True):
    """裁剪三角网格到 ax+by+cz+d 的指定一侧，返回 (vertices, faces)。

    plane 为 [a,b,c,d]；cap=True 要求输入已封闭且能围成实体，并封闭
    截口。默认保留负侧与共面部分。表面裁剪可设 keep_coplanar=False
    去除与平面共面的部分；该选项不能与实体封口并用。内部使用精确构造，
    不修改输入网格。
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
    return _mesh_plane_clip.clip(v, f, coeff.reshape(1, 4), cap, keep == "positive", keep_coplanar)
