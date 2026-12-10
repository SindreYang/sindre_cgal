import numpy as np


def _query_mesh_arrays(mesh):
    """校验三角面索引，避免转换时截断或回绕。"""
    vertices, faces = mesh
    V = np.asarray(vertices, dtype=np.float64, order="C")
    F = np.asarray(faces)
    if V.ndim != 2 or V.shape[1] != 3 or not np.isfinite(V).all():
        raise ValueError("Expected finite Nx3 vertices")
    if F.shape == (0,):
        F = np.empty((0, 3), dtype=np.int32)
    if F.ndim != 2 or F.shape[1] != 3 or F.dtype.kind not in "iu":
        raise ValueError("Expected Mx3 integer face indices")
    if F.size and (F.min() < 0 or F.max() >= len(V) or F.max() > np.iinfo(np.int32).max):
        raise ValueError("Face index out of range")
    return V, np.asarray(F, dtype=np.int32, order="C")
