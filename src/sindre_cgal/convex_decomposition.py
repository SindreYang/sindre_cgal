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


def approximate_convex_cover(
    mesh, *, max_parts=16, max_depth=10, refit=True, max_voxels=1000000,
    volume_error=0.01, split="concavity",
):
    """原生 CGAL 体素近似凸覆盖，返回独立的 (vertices, faces) 凸块。

    输入仍需单个闭合、朝外、无自交的三角壳。split 可为 concavity
    （凹处）或 midpoint（最长轴中点）。volume_error 是局部凸壳与
    体素体积之差的分割启发式阈值，并非最终体积误差保证。
    refit 控制拆分后是否重贴近输入。输出可多覆盖或在接边处重叠，
    不等同精确凸分区；每个独立凸壳做输出验证，不认证整个覆盖的精确性。
    """
    from operator import index

    import numpy as np

    from ._convex_decomposition_3 import approximate

    if split not in ("concavity","midpoint"):
        raise ValueError("split must be 'concavity' or 'midpoint'")
    if not isinstance(refit,(bool,np.bool_)):
        raise TypeError("refit must be bool")
    if any(isinstance(n,(bool,np.bool_)) for n in (max_parts,max_depth,max_voxels)):
        raise TypeError("Voxel and split limits must be integers")
    vertices,faces=_query_mesh_arrays(mesh)
    return approximate(vertices,faces,index(max_parts),index(max_depth),bool(refit),
                       index(max_voxels),float(volume_error),split=="concavity")
