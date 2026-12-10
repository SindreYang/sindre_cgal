"""三角网格的精确半空间裁剪。"""
import numpy as np


def clip_mesh_plane(mesh, plane, *, keep="negative", cap=False):
    """裁剪三角网格到 ax+by+cz+d 的指定一侧，返回 (vertices, faces)。

    plane 为 [a,b,c,d]；cap=True 要求输入已封闭且能围成实体，并封闭
    截口。默认保留负侧，内部使用精确构造，不修改输入网格。
    """
    from compas_cgal import _mesh_plane_clip
    from compas_cgal._mesh_query import _query_mesh_arrays

    if keep not in ("negative", "positive"):
        raise ValueError("keep must be negative or positive")
    coeff = np.asarray(plane, dtype=np.float64)
    if coeff.shape != (4,):
        raise ValueError("Expected four plane coefficients")
    v, f = _query_mesh_arrays(mesh)
    return _mesh_plane_clip.clip(v, f, coeff.reshape(1, 4), cap, keep == "positive")
