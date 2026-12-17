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
    min_edge_length=0.0, directions=None, adjust_directions=True,
):
    """正规化二维有序轮廓的近似平行、正交与共线关系，返回 (K,2) 浮点坐标。

    支持闭合轮廓及开放折线；闭合时允许输入末尾重复首点，输出不重复。
    method='multiple' 使用多个检测到的主方向，max_angle (度) 和
    min_edge_length 仅在此模式下有效；'longest' 使用最长边及其垂直方向。
    directions=(M,2) 指定主方向（'custom'）。adjust_directions=False
    保留多主方向算法的初始估计，不进行自动修正。
    max_offset 控制相邻近共线边的合并距离，不是逐点位移上界。
    输出点数和位置可能改变；拒绝自交轮廓和不合法输出，不做拓扑修复。
    """
    from sindre_cgal import _regularize_contours
    from sindre_cgal.planar_segments import has_segment_intersections

    vertices,mode,prescribed=_contour_options(contour,closed,method,directions,adjust_directions)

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
    result,_=_regularize_contours.directions(
        vertices,bool(closed),mode,float(max_offset),float(max_angle),float(min_edge_length),
        prescribed,bool(adjust_directions),0,-1,
    )
    if intersects(result):
        raise RuntimeError("CGAL regularized contour crosses or overlaps after float64 conversion")
    return result


def _contour_options(contour, closed, method, prescribed, adjust):
    if not isinstance(closed, (bool, np.bool_)) or not isinstance(adjust, (bool, np.bool_)):
        raise TypeError("closed and adjust_directions must be bool")
    if method not in ("multiple", "longest", "custom"):
        raise ValueError("Expected method multiple, longest or custom for principal directions")
    if prescribed is not None and method == "multiple":
        method = "custom"
    if (prescribed is None) == (method == "custom"):
        raise ValueError("Custom direction mode requires prescribed vectors")
    if not adjust and method != "multiple":
        raise ValueError("adjust_directions only applies to multiple principal directions")
    vertices = np.asarray(contour, dtype=np.float64, order="C")
    if vertices.ndim != 2 or vertices.shape[1] != 2 or not np.isfinite(vertices).all():
        raise ValueError("Expected finite ordered (N,2) contour vertices")
    if closed and len(vertices)>1 and np.array_equal(vertices[0], vertices[-1]):
        vertices=vertices[:-1]
    directions = np.empty((0,2)) if prescribed is None else np.asarray(prescribed, dtype=np.float64, order="C")
    return vertices, {"longest":0, "multiple":1, "custom":2}[method], directions


def get_contour_direction_count(contour, *, closed=True, method="multiple", max_angle=10.0,
                                min_edge_length=0.0, directions=None, adjust_directions=True):
    """读取原生主方向个数，不生成或合并轮廓。"""
    from sindre_cgal import _regularize_contours

    p,mode,d=_contour_options(contour,closed,method,directions,adjust_directions)
    return _regularize_contours.directions(
        p,bool(closed),mode,0.0,float(max_angle),float(min_edge_length),d,bool(adjust_directions),1,-1
    )[1]


def orient_contour_edge(contour, edge_index, *, closed=True, method="multiple", max_angle=10.0,
                        min_edge_length=0.0, directions=None, adjust_directions=True):
    """只应用某条轮廓边的原生方向约束，返回该边的两个新端点。"""
    from operator import index

    from sindre_cgal import _regularize_contours

    if isinstance(edge_index,(bool,np.bool_)):
        raise TypeError("edge_index must be an integer")
    p,mode,d=_contour_options(contour,closed,method,directions,adjust_directions)
    return _regularize_contours.directions(
        p,bool(closed),mode,0.0,float(max_angle),float(min_edge_length),d,bool(adjust_directions),2,index(edge_index)
    )[0]


def _segments_2d(segments):
    rows=np.asarray(segments,dtype=np.float64,order="C")
    if rows.ndim!=3 or rows.shape[1:]!=(2,2):
        raise ValueError("Expected (N,2,2) segment endpoints")
    return rows.reshape(-1,4)


def _segment_groups(groups):
    offsets=[0]
    ids=[]
    if groups is not None:
        for group in groups:
            g=np.asarray(group)
            if g.ndim!=1 or g.dtype.kind not in "iu" or len(g)<2:
                raise ValueError("Each group must contain at least two integer segment IDs")
            if int(g.min())<0 or int(g.max())>np.iinfo(np.int32).max:
                raise ValueError("Group index outside int32 range")
            ids.append(g.astype(np.int32))
            offsets.append(offsets[-1]+len(g))
    if offsets[-1]>np.iinfo(np.int32).max:
        raise OverflowError("Too many segment group references")
    flat=np.concatenate(ids) if ids else np.empty(0,dtype=np.int32)
    return np.asarray(offsets,dtype=np.int32).reshape(-1,1),flat.reshape(-1,1)


def _unpack_groups(result):
    offsets,ids=result
    return [ids[a:b].copy() for a,b in zip(offsets,offsets[1:])]


def regularize_segments_2d(segments, *, mode, max_change, groups=None):
    """用 CGAL 规整角度或平行线段偏移；保留每条线段的原始行序。

    segments 为 (N,2,2)，最多 256 条；原生 Delaunay 查询需不同中点。
    mode='angle' 的 max_change 为度，'offset' 为长度；偏移模式要求每组
    已平行。groups 为不交叠的原始行号列表，未列入任何组的线段不动；
    None 将全体作为一组。不依赖 OSQP，使用原生精确二次规划求解器。
    """
    from sindre_cgal import _regularize_segments

    if mode not in ("angle","offset"):
        raise ValueError("mode must be 'angle' or 'offset'")
    offsets,ids=_segment_groups(groups)
    result=_regularize_segments.regularize(
        _segments_2d(segments),mode=="angle",float(max_change),offsets,ids,groups is not None
    )
    return result.reshape(-1,2,2)


def get_segment_groups_2d(segments, *, relation, max_angle=5.0, max_offset=.5, preserve_order=False):
    """按 parallel/orthogonal/collinear 分组，返回原始线段号的数组列表。

    preserve_order=True 时使用 CGAL 保序扫描；遇到不合条件的线段会
    结束当前组，因而不仅影响排序，也可能改变分组成员。
    """
    from sindre_cgal import _regularize_segments

    kinds={"parallel":0,"orthogonal":1,"collinear":2}
    if relation not in kinds:
        raise ValueError("Unsupported segment grouping relation")
    if not isinstance(preserve_order,(bool,np.bool_)):
        raise TypeError("preserve_order must be bool")
    return _unpack_groups(_regularize_segments.groups(
        _segments_2d(segments),kinds[relation],float(max_angle),float(max_offset),bool(preserve_order)
    ))


def get_unique_segments_2d(segments, *, max_angle=5.0, max_offset=.5, preserve_order=False):
    """将近共线组规整为原生代表线段，返回 (M,2,2)，不承诺沿用端点。"""
    from sindre_cgal import _regularize_segments

    if not isinstance(preserve_order,(bool,np.bool_)):
        raise TypeError("preserve_order must be bool")
    return _regularize_segments.unique(_segments_2d(segments),float(max_angle),float(max_offset),
                                        bool(preserve_order)).reshape(-1,2,2)


def get_segment_neighbors_2d(segments, *, groups=None):
    """返回每条线段中点的 Delaunay 邻居原始行号，按组隔离。"""
    from sindre_cgal import _regularize_segments

    offsets,ids=_segment_groups(groups)
    return _unpack_groups(_regularize_segments.neighbors(
        _segments_2d(segments),offsets,ids,groups is not None
    ))
