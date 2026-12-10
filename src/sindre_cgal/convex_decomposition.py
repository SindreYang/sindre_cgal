"""封闭三角壳的精确凸体分解。"""

from ._mesh_query import _query_mesh_arrays


def decompose_convex_pieces(mesh):
    """将一个封闭的有向三角壳分解为凸体列表，每项为 (vertices, faces)。

    输入需是单个连通、朝外、无自交的流形壳，不修改原数组。内部使用精确
    Nef 运算，验证每块的凸性和正有向体积，以及分块体积和等于原体积。
    块之间可共享边界但不重叠内部；分解面和三角化可引入新顶点，各块的面索引独立。
    返回 float64 顶点及 int32 三角面，转换后复查外壳、凸性误差和整体体积，
    不承诺 float64 舍入后的精确共面性。对于复杂凹壳，运行成本可能很高。
    """
    from ._convex_decomposition_3 import decompose

    vertices, faces = _query_mesh_arrays(mesh)
    return decompose(vertices, faces)
