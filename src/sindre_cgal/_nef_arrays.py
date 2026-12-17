"""两种 Nef 核共享的输入形状和面行转换，不在核之间自动转换集合。"""

import numpy as np


def points3(points, *, empty=False):
    """校验有限 (N,3) 坐标，保持 float64 的原二进制精确值。"""
    result = np.asarray(points, dtype=np.float64, order="C")
    if empty and result.shape == (0,):
        result = result.reshape(0, 3)
    if result.ndim != 2 or result.shape[1] != 3 or not np.isfinite(result).all():
        raise ValueError("Expected finite (N,3) Nef points")
    return result


def polylines3(polylines):
    """校验分组并保持输入点顺序，以安全的 int32 偏移传给 CGAL。"""
    offsets = [0]
    nodes = []
    for line in polylines:
        rows = points3(line)
        total = offsets[-1] + len(rows)
        if len(rows) < 2 or total > np.iinfo(np.int32).max:
            raise ValueError("Every Nef polyline needs at least two points within int32 indexing")
        nodes.append(rows)
        offsets.append(total)
    if not nodes:
        raise ValueError("Expected at least one Nef polyline")
    return np.concatenate(nodes), np.asarray(offsets, dtype=np.int32)


def clip_args(coefficients, selection):
    """预校验平面的四个系数和明确的三种选择模式。"""
    c = np.asarray(coefficients, dtype=np.float64)
    if c.shape != (4,) or not np.isfinite(c).all() or not np.any(c[:3] != 0.):
        raise ValueError("Expected finite Nef plane coefficients with a nonzero normal")
    modes = {"closed": 0, "open": 1, "plane": 2}
    if not isinstance(selection, str) or selection not in modes:
        raise ValueError("Expected Nef selection closed, open or plane")
    return (*c, modes[selection])


def mesh_arrays(native_mesh, triangulate):
    """三角化请求返回矩阵；否则保留不同度数的多边形行。"""
    v, faces = native_mesh
    if not triangulate:
        return v, faces
    f = np.asarray(faces, dtype=np.int32)
    if f.ndim != 2 or f.shape[1] != 3:
        raise RuntimeError("CGAL did not return triangular Nef faces")
    return v, f
