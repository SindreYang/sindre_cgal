"""基于 CGAL Mesh_3 的三维体网格生成。"""
from operator import index

from sindre_cgal._mesh_query import _query_mesh_arrays


def tetrahedralize_closed_surface(
    mesh, *, cell_size, facet_size=None, facet_distance=None, edge_size=None,
    facet_angle=25.0, cell_radius_edge_ratio=3.0, feature_angle=60.0,
    max_vertices=200_000, seed=0,
):
    """将一个外向、无自交的闭合三角壳体离散成三维四面体。

    输入为 (vertices, faces) 数组；不支持多个壳体、空腔或多个材料。
    返回 (vertices, tetrahedra, regions, boundary_faces, surface_patches)。
    四面体为正向，边界朝外；regions 与单元逐行对应（当前为单一域），
    surface_patches 与边界面逐行对应，为 CGAL 特征检测生成的分片编号。
    尺寸按原始坐标单位：cell_size / facet_size 为对应空外接球半径上界；
    edge_size 为保护特征的采样尺寸；facet_distance 为表面近似距离。
    两种角度以度为单位；facet_angle 限于 (0, 30]，radius-edge 比不小于 2。
    锐边按 feature_angle 保护。输出为受约束的近似网格，不保留输入索引，
    未运行 CGAL 的可选 sliver 优化。触及顶点预算时抛异常，不返回部分网格。
    """
    from sindre_cgal import _volume_meshing

    vertices, faces = _query_mesh_arrays(mesh)
    size = float(cell_size)
    return _volume_meshing.tetrahedralize(
        vertices, faces,
        size if edge_size is None else float(edge_size),
        size if facet_size is None else float(facet_size),
        size / 10 if facet_distance is None else float(facet_distance),
        size, float(facet_angle), float(cell_radius_edge_ratio), float(feature_angle),
        index(max_vertices), index(seed),
    )
