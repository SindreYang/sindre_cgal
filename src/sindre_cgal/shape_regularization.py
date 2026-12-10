"""保持输入行号的原生几何正规化。"""
import numpy as np


def regularize_planes(
    points, planes, labels, *, parallel=True, orthogonal=False, coplanar=True,
    symmetry_axis=None, max_angle=10.0, max_offset=.01,
):
    """正规化已拟合的三维平面关系，返回同顺序 (M,4) 系数。

    points 为 (N,3)，planes 为 (M,4) 的 (a,b,c,d)，满足 ax+by+cz+d=0。
    labels 是逐点整数平面行号；-1 的点不参与，每个平面至少需要一个已分配点。
    输出单位法线朝向尽量与对应输入一致；输入数组不修改。

    可选择近似平行、正交及共面关系；共面需要 parallel 为真。
    symmetry_axis 控制法线与指定三维轴的夹角，不移动点云。由于固定版 CGAL 的
    正交实现使用该轴，orthogonal=True 时必须提供 symmetry_axis。
    max_angle 用度，范围 (0,45)；max_offset 用原坐标单位。两者是 CGAL 的
    候选关系容差，并非保证所有候选同时严格满足。无平面检测或重新分配。
    """
    from sindre_cgal import _regularize_planes

    x=np.asarray(points,dtype=np.float64,order="C")
    p=np.asarray(planes,dtype=np.float64,order="C")
    ids=np.asarray(labels)
    if x.ndim!=2 or x.shape[1]!=3 or p.ndim!=2 or p.shape[1]!=4:
        raise ValueError("Expected (N,3) points and (M,4) planes")
    if ids.shape!=(len(x),) or ids.dtype.kind not in "iu":
        raise ValueError("Expected one integer plane label per point")
    if ids.size and (ids.min()<-1 or ids.max()>=len(p) or ids.max()>np.iinfo(np.int32).max):
        raise ValueError("Plane label out of range")
    if not all(isinstance(t,(bool,np.bool_)) for t in (parallel,orthogonal,coplanar)):
        raise TypeError("parallel, orthogonal and coplanar must be boolean")
    axis=(np.array([0.,0.,1.]) if symmetry_axis is None
          else np.asarray(symmetry_axis,dtype=np.float64))
    if axis.shape!=(3,):
        raise ValueError("Expected a three-dimensional symmetry axis")
    return _regularize_planes.regularize(
        x,p,np.asarray(ids,dtype=np.int32,order="C"),
        bool(parallel),bool(orthogonal),bool(coplanar),symmetry_axis is not None,
        axis,float(max_angle),float(max_offset),
    )


def regularize_contour_2d(
    contour, *, max_offset, closed=True, method="multiple", max_angle=10.0,
    min_edge_length=0.0,
):
    """正规化二维有序轮廓的近似平行、正交与共线关系，返回 (K,2) 浮点坐标。

    支持闭合轮廓及开放折线；闭合时允许输入末尾重复首点，输出不重复。
    method='multiple' 使用多个检测到的主方向，max_angle (度) 和
    min_edge_length 仅在此模式下有效；'longest' 使用最长边及其垂直方向。
    max_offset 控制相邻近共线边的合并距离，不是逐点位移上界。
    输出点数和位置可能改变；拒绝自交轮廓和不合法输出，不做拓扑修复。
    """
    from sindre_cgal import _regularize_contours
    from sindre_cgal.planar_segments import has_segment_intersections

    if not isinstance(closed,(bool,np.bool_)):
        raise TypeError("closed must be boolean")
    if not isinstance(method,str) or method not in ("multiple","longest"):
        raise ValueError("Expected multiple or longest principal-direction method")
    vertices=np.asarray(contour,dtype=np.float64,order="C")
    if vertices.ndim!=2 or vertices.shape[1]!=2 or not np.isfinite(vertices).all():
        raise ValueError("Expected finite ordered (N,2) contour vertices")
    if closed and len(vertices)>1 and np.array_equal(vertices[0],vertices[-1]):
        vertices=vertices[:-1]

    def intersects(rows):
        if len(rows)<3 or len(np.unique(rows,axis=0))!=len(rows):
            return False
        if closed:
            edges=np.stack([rows,np.roll(rows,-1,axis=0)],axis=1)
        else:
            edges=np.stack([rows[:-1],rows[1:]],axis=1)
        return has_segment_intersections(edges)

    if intersects(vertices):
        raise ValueError("Contour must not self-intersect")
    result=_regularize_contours.regularize(
        vertices,bool(closed),method=="multiple",float(max_offset),
        float(max_angle),float(min_edge_length),
    )
    if intersects(result):
        raise RuntimeError("CGAL regularized contour crosses or overlaps after float64 conversion")
    return result
