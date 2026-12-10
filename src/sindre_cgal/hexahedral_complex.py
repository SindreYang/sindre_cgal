"""已知六面体的原生跨维拓扑与外表面。"""

import numpy as np


def get_hexahedral_incidence(vertices, cells):
    """拼合已有六面体，返回 (facets, cell_facets, signs, facet_cells, boundary)。

    vertices 为有限 (N,3)，cells 为 (M,8) 整数索引。每单元采用两个
    同序四边环 [0,1,2,3]、[4,5,6,7]，0→4 等连接两环；第一环从第二环
    看为逆时针。仅支持严格凸六面体及精确共面的凸四边形面，不自动焊接。
    要求原始单元无重叠且为共形面接合；不执行非邻接单元全局相交检测。

    facets 为 (F,4) 有向原顶点编号，面朝第一个所属单元的外侧。
    cell_facets 和 signs 为 (M,6)，分别存面行号与相对于该面的朝向，
    六个位置按 0321、4567、0154、1265、2376、3047 的本地顶点顺序。
    facet_cells 为 (F,2) 原始单元行号，外面第二列 -1；boundary 为
    (B,) 无相邻单元的面行号（包含空腔壁），facets[boundary] 给出有向边界。全部 int32。
    面编号按输入单元及本地面首次出现顺序稳定排列；输入数组不被修改。
    """
    from sindre_cgal import _hexahedral_complex

    v = np.asarray(vertices, dtype=np.float64, order="C")
    c = np.asarray(cells)
    if v.ndim != 2 or v.shape[1] != 3 or len(v) > np.iinfo(np.int32).max:
        raise ValueError("Expected (N,3) hexahedral vertex coordinates")
    if c.ndim != 2 or c.shape[1] != 8 or c.dtype.kind not in "iu":
        raise ValueError("Expected (M,8) integer hexahedron indices")
    if c.size and (c.min() < 0 or c.max() >= len(v)):
        raise ValueError("Hexahedron vertex index out of range")
    return _hexahedral_complex.build(v, np.asarray(c, dtype=np.int32, order="C"))
