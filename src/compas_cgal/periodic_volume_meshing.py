"""周期性标量场的三维体网格生成。"""
from operator import index

import numpy as np


def generate_periodic_volume_mesh(
    values, *, level=0.0, cell_size, facet_size=None, facet_distance=None,
    facet_angle=25.0, cell_radius_edge_ratio=3.0, mesh_both=True, max_vertices=100_000, seed=0,
):
    """在单位周期立方体 [0,1)^3 内生成原生 CGAL 周期四面体网格。

    (nx,ny,nz) 标量网格的第 (i,j,k) 点位于 (i/nx,j/ny,k/nz)，
    不重复提供周期末端；跨周期三线性插值。每个轴至少有四个样本。
    插值低于 level 的材料为 1，另一侧默认为 2；mesh_both=False 时另一侧为空域 0。
    输入应表示可细化的常规材料界面，不应有零等值平台或奇异交叉。
    尺寸使用单位周期长度；不启用可选的后处理优化。

    返回 (vertices, tetrahedra, cell_offsets, materials, facets, facet_offsets, patches)。
    逐单元、逐角的整数偏移用于恢复实际位置：vertices[tetrahedra]+cell_offsets。
    facets 同理；patches 按面编号为 [1,2]（仅负相网格为 [1,0]），
    面朝向由材料 1 指向另一侧。达到预算或无法取得有效域时抛异常。
    """
    from compas_cgal import _periodic_volume_meshing

    field = np.asarray(values, dtype=np.float64, order="C")
    if field.ndim != 3 or min(field.shape) < 4:
        raise ValueError("Expected (nx,ny,nz) grid with four or more samples per axis")
    if not isinstance(mesh_both, (bool, np.bool_)):
        raise TypeError("mesh_both must be boolean")
    nx, ny, nz = field.shape
    size = float(cell_size)
    v, t, to, m, f, fo, p = _periodic_volume_meshing.generate(
        field.reshape(nx, -1), ny, nz, float(level), bool(mesh_both), size,
        size if facet_size is None else float(facet_size),
        size/10. if facet_distance is None else float(facet_distance),
        float(facet_angle), float(cell_radius_edge_ratio), index(max_vertices), index(seed),
    )
    return v, t, to.reshape(-1,4,3), m, f, fo.reshape(-1,3,3), p
