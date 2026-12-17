"""显式 CORE 平方根内核用于小型曲面测地距离查询。"""
from operator import index

import numpy as np

from ._mesh_query import _query_mesh_arrays


def _indices(rows, n, name, limit):
    values = np.asarray(rows, dtype=object)
    if values.ndim != 1 or len(values) > limit:
        raise ValueError(f"Expected at most {limit} {name} rows")
    indices = np.empty(len(values), dtype=np.int32)
    for i, value in enumerate(values):
        try:
            if isinstance(value, (bool, np.bool_)):
                raise TypeError
            row = index(value)
        except TypeError:
            raise ValueError(f"{name} must be integer vertex indices") from None
        if not 0 <= row < n:
            raise ValueError(f"{name} vertex index out of range")
        indices[i] = row
    return indices


def get_exact_sqrt_geodesic_distances(mesh, sources, targets=None, *, return_sources=False):
    """用 CGAL 的 CORE 精确平方根内核求顶点曲面距离，不改变默认后端。

    参数是 (顶点, 三角面) 数组与顶点行号；目标省略时查询全部顶点。
    限 4096 个顶点、8192 个面、64 个源。不可达为 inf，源序号为 -1。
    其余源序号按输入 sources 的位置，重复源保留首次位置。

    这是数值内核选项，不保证 CGAL 6.2.1 所有判断步骤均精确，例如鞍点
    角度仍转浮点。结果用 float64 返回。较大网格应使用默认 geodesics。
    """
    from ._geodesics_exact_sqrt import distances

    vertices, faces = _query_mesh_arrays(mesh)
    if len(vertices) > 4096 or len(faces) > 8192:
        raise ValueError("CORE geodesics require up to 4096 vertices and 8192 faces")
    source_rows = _indices(sources, len(vertices), "Source", 64)
    if not len(source_rows):
        raise ValueError("At least one CORE geodesic source is required")
    if targets is None:
        target_rows = np.arange(len(vertices), dtype=np.int32)
    else:
        target_rows = _indices(targets, len(vertices), "Target", 4096)
    result, nearest = distances(vertices, faces, source_rows, target_rows)
    return (result, nearest) if return_sources else result
