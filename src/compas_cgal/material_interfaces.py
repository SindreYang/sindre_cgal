"""已有多材料四面体网格的原生界面复形。"""

import operator

import numpy as np


def get_material_interfaces(vertices, cells, materials, material=None):
    """提取已有体网格的界面，不重网格化：返回 (faces, face_cells, face_materials, junction_edges)。

    vertices 为有限 (N,3) 数组，cells 为 (M,4) 整数索引；
    materials 为 (M,) 正 int32 范围的材料号。体网格须为共形的
    四面体复形，允许任意单元局部顺序、独立体组件和空腔；不做
    非邻接单元的全局相交审查。

    faces (F,3) 保留输入顶点号；face_cells (F,2) 为对应原单元
    行号；face_materials (F,2) 为两侧材料号。同材料共有面不返回。
    面法向从第一侧指向第二侧。外表面从内部指向外部，第二侧单元
    为 -1、材料为 0。内部面默认从较小材料号指向较大材料号。
    material 可选正整数，仅返回该材料边界并从该材料向外；
    未出现的材料返回空结果。

    junction_edges (J,2) 是 SMDS_3 判定有三片或更多界面三角面
    共边的原顶点对。多个材料共边等情况不会被误当成某一材料
    边界的错误；选取单一材料时，仅在选中界面上计算。均为 int32，
    面按无向顶点号排序，边按端点号排序。不会修改输入。
    """
    from compas_cgal import _material_interfaces

    v = np.asarray(vertices, dtype=np.float64, order="C")
    c = np.asarray(cells)
    m = np.asarray(materials)
    limit = np.iinfo(np.int32).max
    if v.ndim != 2 or v.shape[1] != 3 or len(v) >= limit:
        raise ValueError("Expected (N,3) tetrahedral vertex coordinates")
    if c.ndim != 2 or c.shape[1] != 4 or c.dtype.kind not in "iu":
        raise ValueError("Expected (M,4) integer tetrahedron indices")
    if c.size and (c.min() < 0 or c.max() >= len(v)):
        raise ValueError("Tetrahedron vertex index out of range")
    if m.ndim != 1 or len(m) != len(c) or m.dtype.kind not in "iu":
        raise ValueError("Expected one integer material per tetrahedron")
    if m.size and (m.min() <= 0 or m.max() > limit):
        raise ValueError("Expected positive int32 material IDs")
    if material is None:
        selected = 0
    else:
        if isinstance(material, (bool, np.bool_)):
            raise TypeError("Expected integer material selector")
        selected = operator.index(material)
        if not 0 < selected <= limit:
            raise ValueError("Expected a positive int32 material selector")
    return _material_interfaces.interfaces(v, np.asarray(c, dtype=np.int32, order="C"),
                                            np.asarray(m, dtype=np.int32, order="C"), selected)
