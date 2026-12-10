"""体素标量场定义的有界多材料非周期体网格生成。"""
from operator import index

import numpy as np


def generate_labeled_volume_mesh(
    fields, *, cell_size, material_ids=None, origin=(0.,0.,0.), spacing=(1.,1.,1.),
    facet_size=None, facet_distance=None, facet_angle=25., cell_radius_edge_ratio=3.,
    max_vertices=100_000, seed=0,
):
    """从规则网格的有界材料场生成原生 CGAL Mesh_3 四面体。

    fields 形状 (M,nx,ny,nz) 或单材料 (nx,ny,nz)，同原点及各轴采样间隔；
    三线性插值后，首个负值场决定材料，其他点为空域 0。所有场在六个边界
    网格面上必须严格为正，且每个正整数材料号有未被优先材料遮挡的负样本。
    适用于能被规则采样解析的材料区域（如嵌套或分离的闭合界面）。不保证三相
    相交或其他退化等值面能被恢复；发现界面和邻域标签不一致时拒绝输出。
    几何尺寸参数与 origin/spacing 使用同一坐标单位。

    返回 (vertices, tetrahedra, materials, interface_faces, interface_materials)。
    四面体按正向排列；逐界面的 (from,to) 为方向，内界面从较小标签指向较大，
    外界面从实体指向外部 0。不返回空域四面体，不做周期拼接。
    不能恢复材料、界面或达到顶点预算时抛异常，不返回部分网格。
    """
    from compas_cgal import _labeled_volume_meshing

    data=np.asarray(fields,dtype=np.float64,order="C")
    if data.ndim==3:
        data=data[None,...]
    if data.ndim!=4 or not data.shape[0] or min(data.shape[1:])<4:
        raise ValueError("Expected finite (M,nx,ny,nz) grid fields, with at least four samples per axis")
    count,nx,ny,nz=data.shape
    if material_ids is None:
        material_ids=np.arange(1,count+1,dtype=np.int32)
    ids=np.asarray(material_ids)
    if ids.shape!=(count,) or ids.dtype.kind not in "iu":
        raise ValueError("Expected one integer ID per material field")
    if ids.min()<=0 or ids.max()>np.iinfo(np.int32).max:
        raise ValueError("Material IDs must be positive int32 values")
    start=np.asarray(origin,dtype=np.float64)
    step=np.asarray(spacing,dtype=np.float64)
    if start.shape!=(3,) or step.shape!=(3,):
        raise ValueError("Expected three-dimensional origin and spacing")
    size=float(cell_size)
    return _labeled_volume_meshing.generate(
        data.reshape(count*nx,ny*nz),np.asarray(ids,dtype=np.int32,order="C"),
        nx,ny,nz,start,step,size,size if facet_size is None else float(facet_size),
        size/10. if facet_distance is None else float(facet_distance),
        float(facet_angle),float(cell_radius_edge_ratio),index(max_vertices),index(seed),
    )
