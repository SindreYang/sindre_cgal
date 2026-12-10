"""闭合三角壳的三维共形约束 Delaunay 剖分。"""
from compas_cgal._mesh_query import _query_mesh_arrays


def get_constrained_tetrahedralization(mesh):
    """返回 CGAL 三维 PLC 共形约束剖分及原始面、点追溯。

    输入 (vertices, faces) 是不自交、外向、只有一个连通组件的闭合三角壳。
    每个三角面独立约束；不支持多壳、空腔、内部约束面或开放输入。

    返回 (vertices, tetrahedra, interior, constrained_faces, source_faces, source_vertices)。
    tetrahedra 含凸包内所有有限正向四面体；interior 为逐单元布尔掩码，
    True 指壳内。constrained_faces 是朝外三角面子片，source_faces 是其输入面行号。
    source_vertices 为逐点输入行号，-1 表示算法插入的 Steiner 点。
    拓扑来自原生约束剖分；点坐标采用 CGAL 浮点构造，不作四面体质量细化，可能出现薄片单元。
    """
    from compas_cgal import _constrained_tetrahedralization

    v, t, inside, f, src_f, src_v = _constrained_tetrahedralization.tetrahedralize(
        *_query_mesh_arrays(mesh),
    )
    return v, t, inside.astype(bool, copy=False), f, src_f, src_v
