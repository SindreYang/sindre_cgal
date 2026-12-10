"""不改变面、顶点编号和边界的 CGAL 三角面角度平滑。"""

from operator import index

import numpy as np

from ._mesh_query import _query_mesh_arrays


def _indices(values, count, dim):
    values = np.asarray(values)
    if not values.size and values.shape == (0,):
        return np.empty((0,) if dim == 1 else (0, 2), dtype=np.int32)
    if values.ndim != dim or (dim == 2 and values.shape[1] != 2) or values.dtype.kind not in "iu":
        raise ValueError("Expected integer fixed vertex indices or (E,2) edge indices")
    if values.size and (int(values.min()) < 0 or int(values.max()) >= count
                        or int(values.max()) > np.iinfo(np.int32).max):
        raise ValueError("Constraint index out of range")
    return np.asarray(values, dtype=np.int32, order="C")


def smooth_mesh_angles(mesh, *, iterations=10, fixed_vertices=(), constrained_edges=(), project=True):
    """执行原生 CGAL 角度平滑，返回 (vertices, faces)，不改变输入。

    仅移动未固定的顶点；所有原始边界顶点、fixed_vertices 和
    constrained_edges 两端保持坐标精确不变。受限边必须在输入网格中。
    保留每个顶点、三角面原始行号和三角面绕序，不分割、折叠或翻转边。
    project=True 时每轮投影至原始曲面。复查实际输出的局部翻面、自相交及
    全局最小角；只有安全的结果可返回，不能改进的网格可能保持原样。

    要求无退化面、孤立顶点、非流形顶点或自相交的有向三角网格。
    只启用 CGAL 角度阶段；面积优化需要 Ceres，不在此接口中。
    """
    from ._mesh_angle_smoothing import smooth

    if isinstance(iterations, (bool, np.bool_)):
        raise TypeError("iterations must be an integer")
    iterations = index(iterations)
    if not 1 <= iterations <= 2048:
        raise ValueError("iterations must be in [1,2048]")
    if not isinstance(project, (bool, np.bool_)):
        raise TypeError("project must be a boolean")
    vertices, faces = _query_mesh_arrays(mesh)
    result = smooth(vertices, faces, _indices(fixed_vertices, len(vertices), 1),
                    _indices(constrained_edges, len(vertices), 2), iterations, bool(project))
    return result, faces.copy()
