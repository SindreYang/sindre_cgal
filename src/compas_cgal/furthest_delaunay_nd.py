"""高维点集的最远点 Delaunay 精确剖分。"""

import numpy as np


def get_furthest_delaunay_triangulation(points):
    """返回高维最远点 Delaunay 的 (cells, representatives)。

    points 为 (N,D)，4 <= D <= 8，须在原空间满秩。保留 int64
    范围内的整数精度；浮点以其 float64 精确二进制值作计算。
    cells 为正向 (M,D+1) int32 单纯形，外接球包含全部源点；
    representatives 把各源行映射至同坐标首个原始行。内部点不
    出现在最远点单元。共球时可有多种等效剖分，不保证换序结果相同。

    本函数采用现代 CGAL 的动态维三角剖分，精确构造抛物面抬升
    后选择上壳并投影。不是通常的最近点 Delaunay；高维点集的
    中间剖分及输出大小均可能很大。
    """
    from compas_cgal import _furthest_delaunay_nd

    a = np.asarray(points)
    if a.ndim != 2:
        raise ValueError("Expected an (N,D) point array")
    if a.dtype.kind in "iu":
        if a.dtype.kind == "u" and a.size and a.max() > np.uint64(np.iinfo(np.int64).max):
            raise ValueError("Coordinates exceed signed int64 capacity")
        return _furthest_delaunay_nd.integer(np.asarray(a, dtype=np.int64, order="C"))
    if a.dtype.kind != "f":
        raise TypeError("Expected integer or floating point coordinates")
    if a.dtype.itemsize > np.dtype(np.float64).itemsize:
        raise TypeError("Floating point coordinates wider than float64 are not supported")
    return _furthest_delaunay_nd.floating(np.asarray(a, dtype=np.float64, order="C"))
