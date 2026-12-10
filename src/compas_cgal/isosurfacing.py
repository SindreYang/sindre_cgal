"""规则格点标量场等值面。"""
import numpy as np


def get_grid_isosurface(values, level=0.0, *, origin=(0, 0, 0), spacing=(1, 1, 1),
                        method="topological_marching_cubes", quads=False):
    """返回 (vertices, faces)：标量 values[i,j,k] 位于 origin+spacing*(i,j,k)。

    支持 marching_cubes、topological_marching_cubes、dual_contouring。
    仅 dual_contouring 可用 quads=True。场穿出采样域时不补边界。
    返回的是等值面多边形，不保证任意输入均为流形；退化多边形抛异常。
    """
    from compas_cgal import _grid_isosurface

    methods = {"marching_cubes": 0, "topological_marching_cubes": 1, "dual_contouring": 2}
    if not isinstance(method, str) or method not in methods:
        raise ValueError("Unknown isosurfacing method")
    if not isinstance(quads, (bool, np.bool_)):
        raise TypeError("quads must be a boolean")
    grid = np.asarray(values, dtype=np.float64, order="C")
    if grid.ndim != 3 or min(grid.shape) < 2:
        raise ValueError("Expected an (nx, ny, nz) grid with at least two samples per axis")
    nx, ny, nz = grid.shape
    return _grid_isosurface.extract(
        grid.reshape(nx, -1), ny, nz, np.asarray(origin, dtype=np.float64),
        np.asarray(spacing, dtype=np.float64), float(level), methods[method], bool(quads),
    )
