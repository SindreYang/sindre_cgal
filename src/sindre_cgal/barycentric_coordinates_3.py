"""四面体与三角多面体的三维重心坐标。"""

import numpy as np

from ._mesh_query import _query_mesh_arrays


def get_tetrahedron_barycentric_coordinates(tetrahedron, queries):
    """对 (4,3) 非共面顶点及 (Q,3) 查询返回 (Q,4) 浮点权重。

    顶点行顺序决定列顺序；允许两种朝向。边界可求值；域外查询保留
    有符号仿射坐标。内部精确计算，结果转为 float64。
    """
    from ._barycentric_coordinates_3 import tetrahedron as compute

    return compute(
        np.asarray(tetrahedron, dtype=np.float64, order="C"),
        np.asarray(queries, dtype=np.float64, order="C"),
    )


def get_polyhedron_barycentric_coordinates(mesh, queries, *, method="mean_value",
                                           policy="fast", extrapolate=False):
    """返回 (Q,N) 权重，每列对应闭合三角笼的一个原始顶点。

    要求笼的各面一致朝外、连通、流形、无自相交。mean_value 支持凹笼，
    discrete_harmonic、wachspress 要求凸笼。默认外部查询整行 NaN；
    extrapolate=True 在远离面支撑平面时允许有符号外推。
    边界使用实际所在三角面权重，不将支撑平面的域外位置当作边界。
    mean_value 内部查询恰落在凹面支撑平面的延长部时，上游公式有奇点；
    此类查询和不稳定的浮点结果抛出 RuntimeError，不静默切换算法。
    policy="fast_with_edge_cases" 启用 CGAL 近面投影；投影超出实际
    三角面时拒绝，默认 fast 不改变既有内部、精确边界语义。
    """
    from ._barycentric_coordinates_3 import polyhedron as compute

    methods = {"mean_value": 0, "discrete_harmonic": 1, "wachspress": 2}
    if not isinstance(method, str) or method not in methods:
        raise ValueError("Unknown 3D barycentric coordinate method")
    if not isinstance(policy, str) or policy not in ("fast", "fast_with_edge_cases"):
        raise ValueError("Unknown 3D barycentric computation policy")
    vertices, faces = _query_mesh_arrays(mesh)
    return compute(vertices, faces, np.asarray(queries, dtype=np.float64, order="C"), methods[method],
                   policy == "fast_with_edge_cases", bool(extrapolate))


def get_polyhedron_boundary_coordinates(mesh, queries):
    """返回闭合凸三角笼的 (位置分类, 原生边界权重)。

    -1 为外部、0 为实际有限三角面边界、1 为内部。非边界权重为 NaN。
    仅边界调用 CGAL 原生公式，不将接近无限面延长线误作边界。
    """
    from ._barycentric_coordinates_3 import boundary

    vertices, faces = _query_mesh_arrays(mesh)
    return boundary(vertices, faces, np.asarray(queries, dtype=np.float64, order="C"))
