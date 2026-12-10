"""沿输入网格现有的边生成切缝。"""

import numpy as np

from compas_cgal._mesh_query import _query_mesh_arrays


def cut_mesh_seams(mesh, seam_edges):
    """返回 (vertices, faces, source_vertex, seam_sides)。

    seam_edges 为 (K,2) 原顶点索引。只能切真实、内部且不重复的边，
    不自动寻找路径或新增几何顶点。允许网格已有边界或多个分量。
    三角面顺序和绕序不变；源顶点没有位移，只在切缝处按需复制。
    每个原顶点保留原行号，额外副本追加；source_vertex 逐行指向原顶点。

    seam_sides 为 (K,2,2) 新顶点索引：每条切缝的两个边界副本沿
    输入边方向给出。若裂口两端均不拆分，普通三角索引无法表达同端点
    的两条独立边，函数报错，不静默缝回原边。
    """
    from compas_cgal import _mesh_seams

    v, f = _query_mesh_arrays(mesh)
    edges = np.asarray(seam_edges)
    if edges.shape == (0,):
        edges = np.empty((0, 2), dtype=np.int32)
    if edges.ndim != 2 or edges.shape[1] != 2 or edges.dtype.kind not in "iu":
        raise ValueError("Expected (K,2) integer seam edges")
    if edges.size and (edges.min() < 0 or edges.max() >= len(v) or edges.max() > np.iinfo(np.int32).max):
        raise ValueError("Seam vertex index out of range")
    ov, of, source, sides = _mesh_seams.cut(v, f, np.asarray(edges, dtype=np.int32, order="C"))
    return ov, of, source, sides.reshape(len(sides), 2, 2)
