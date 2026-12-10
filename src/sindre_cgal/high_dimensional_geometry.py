"""高维点集的原生 CGAL 欧氏几何。"""
import numpy as np


def get_delaunay_triangulation(points):
    """返回 4 至 8 维点集的 (cells, neighbors, hull, representatives)。

    cells 为正向单纯形的原行号，每行 D+1 列。neighbors[i,j] 是去掉该行
    第 j 点后邻接的单纯形行号；-1 表示凸包。hull 为有向凸包面，每行 D 列。
    representatives 逐行指向同坐标首次出现的原输入下标。
    要求覆盖整个 D 维；共球输入可能有多种等价剖分，不保证编号唯一。
    仅欧氏无权模式，高维或大量点的单元数量可能很大。
    """
    from ._delaunay_nd import triangulate

    array = np.asarray(points, dtype=np.float64, order="C")
    if array.ndim != 2:
        raise ValueError("Expected an NxD point array")
    return triangulate(array)
