"""三角网格约束形变。"""
import operator

import numpy as np

from sindre_cgal import _surface_deformation  # type: ignore
from sindre_cgal._mesh_query import _query_mesh_arrays


def _indices(values, name, vertex_count):
    ids = np.asarray(values)
    if ids.ndim != 1 or ids.dtype.kind not in "iu":
        raise ValueError(f"{name} must be a one-dimensional integer index array")
    if ids.size and (ids.min() < 0 or ids.max() >= vertex_count or ids.max() > np.iinfo(np.int32).max):
        raise ValueError(f"{name} index out of range")
    return np.asarray(ids, dtype=np.int32, order="C")[:, None]


def deform_mesh(mesh, roi, controls, target_positions, *, method="spokes_and_rims",
                iterations=10, tolerance=1e-4, sre_arap_alpha=None):
    """将控制点移到目标坐标，只允许 ROI 内顶点变动。

    方法可选 arap、spokes_and_rims、sre_arap。返回原顶点顺序的新坐标，
    不修改输入，不自动修复自交或改变面连接。

    sre_arap_alpha 仅用于 sre_arap，控制相邻顶点旋转的平滑程度。
    None 沿用 CGAL 6.2.1 的默认值 0.02；显式值必须为非负有限数，
    0 表示不加入旋转平滑项。硬控制点和 ROI 规则不变。
    """
    if sre_arap_alpha is not None and method != "sre_arap":
        raise ValueError("sre_arap_alpha is only available for the sre_arap method")
    alpha = 0.02 if sre_arap_alpha is None else float(sre_arap_alpha)
    if not np.isfinite(alpha) or alpha < 0:
        raise ValueError("sre_arap_alpha must be finite and non-negative")
    vertices, faces = _query_mesh_arrays(mesh)
    return _surface_deformation.deform(
        vertices, faces, _indices(roi, "ROI", len(vertices)),
        _indices(controls, "control", len(vertices)),
        np.asarray(target_positions, dtype=np.float64, order="C"),
        operator.index(iterations), float(tolerance), method, alpha,
    )
