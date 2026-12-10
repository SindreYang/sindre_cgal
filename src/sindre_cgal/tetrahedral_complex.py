"""已有四面体网格的有向面与有序边星。"""

import numpy as np


def get_tetrahedral_incidence(vertices, cells):
    """返回已有共形四面体网格的有向面、邻接和边星，不重建网格。

    vertices 为 (N,3) 有限坐标，cells 为 (M,4) 原顶点整数索引，
    单元允许任意顶点顺序。返回七个 int32 数组：
    faces (F,3) 是朝 first 单元外向的原顶点编号；
    face_cells (F,2) 是两侧原单元行号，边界第二列为 -1；
    cell_faces (M,4) 和 neighbors (M,4) 按输入单元的对顶点槽位索引；
    edges (E,2) 是按行号字典序排列的无向边；
    edge_offsets (E+1,) 和 edge_cells (6M,) 以 CSR 给出每条边的
    原单元行号，按 CGAL 围绕低编号指向高编号的顺序保存；
    内边以最小单元号开头，边界边从边界扇起始端开始。
    外表面可取 faces[face_cells[:,1] == -1]，包括空腔壁。

    同一拓扑顶点应使用相同索引。本函数验证精确有向体积、共有面的
    两侧和连通边星；不焊接，不检查非邻接单元的全局相交，也不替代
    完整的体网格流形认证。允许未使用的坐标。空输入返回形状一致的数组。
    """
    from sindre_cgal import _tetrahedral_complex

    v = np.asarray(vertices, dtype=np.float64, order="C")
    c = np.asarray(cells)
    if v.ndim != 2 or v.shape[1] != 3 or len(v) >= np.iinfo(np.int32).max:
        raise ValueError("Expected (N,3) tetrahedral vertex coordinates")
    if c.ndim != 2 or c.shape[1] != 4 or c.dtype.kind not in "iu":
        raise ValueError("Expected (M,4) integer tetrahedron indices")
    if c.size and (c.min() < 0 or c.max() >= len(v)):
        raise ValueError("Tetrahedron vertex index out of range")
    return _tetrahedral_complex.build(v, np.asarray(c, dtype=np.int32, order="C"))
