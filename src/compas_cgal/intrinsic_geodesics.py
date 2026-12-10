"""CGAL 内蕴 Delaunay 测地热法的独立源策略。"""

import numpy as np

from ._mesh_query import _query_mesh_arrays


def get_intrinsic_heat_geodesic_distances(mesh, sources):
    """以 CGAL 内蕴 Delaunay 热法逐源求距离，再取逐顶点最小值。

    接受单一连通的定向流形三角面（可有边界）及原始顶点整数行号；
    返回 (N,) float64 距离，源点严格为零，输入顶点、三角面不修改。
    内蕴 Delaunay 翻边只用于求解，不返回改动网格。非源距离是数值近似，
    不保证精确测地线或严格下界。退化或无法可靠表示的输出会报错。

    多源时复用一次分解，但逐源独立求解。不调用 CGAL 联合多源势值折叠。
    唯一源点数量乘顶点数最多 3,000 万；超限用现有默认热法或缩小输入。
    本接口不改变 geodesics 模块既有默认求解器。
    """
    from ._intrinsic_heat_geodesics import estimate

    vertices, faces = _query_mesh_arrays(mesh)
    rows = np.asarray(sources)
    if rows.ndim == 0:
        rows = rows.reshape(1)
    if rows.ndim != 1 or rows.dtype.kind not in "iu" or not rows.size:
        raise ValueError("Expected one or more integer source vertex indices")
    if int(rows.min()) < 0 or int(rows.max()) >= len(vertices) or int(rows.max()) > np.iinfo(np.int32).max:
        raise ValueError("Source vertex index out of range")
    return estimate(vertices,faces,np.asarray(rows,dtype=np.int32,order="C"))
