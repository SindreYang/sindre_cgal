"""二维带质量点集的最优传输图重建。"""
from operator import index

import numpy as np

from sindre_cgal.planar_segments import has_segment_intersections


def reconstruct_pointset_2d(
    points, *, masses=None, target_vertices=None, max_collapses=None,
    wasserstein_tolerance=None, relocation_steps=0,
):
    """返回 (vertices, edges, isolated, source_rows, stats)；可表示开放曲线、点和分支。

    points 为 (N,2) 的无序样本，masses 为可选正质量，同坐标质量相加。
    target_vertices、max_collapses、wasserstein_tolerance 至少给一个，首次满足条件即停止。
    目标顶点数指 CGAL 内部的候选顶点，不一定等于有效图顶点数。容差按坐标单位，
    是最优传输折叠的代价阈值，不是 Hausdorff 上界。relocation_steps 控制
    每次折叠后的原生拟合微调 (0–10)，默认不移动保留的点。

    edges 是无向 (M,2) 索引；isolated 为没有入边的顶点索引。与原样本坐标相同的输出点的
    source_rows 是对应首个输入行号，否则为 -1；它不是被吸收样本的映射。
    stats 给出停止原因、折叠数、剩余候选点数。图可能包含多个分量，不补洞、不封口。
    """
    from sindre_cgal import _transport_reconstruction_2

    xy=np.asarray(points,dtype=np.float64,order="C")
    if xy.ndim!=2 or xy.shape[1]!=2:
        raise ValueError("Expected (N,2) sample points")
    weights=(np.ones(len(xy),dtype=np.float64) if masses is None
             else np.asarray(masses,dtype=np.float64,order="C"))
    if weights.shape!=(len(xy),):
        raise ValueError("Expected (N,) sample masses")
    v,e,isolated,source,steps,remaining,reason=_transport_reconstruction_2.reconstruct(
        xy,weights,None if target_vertices is None else index(target_vertices),
        None if max_collapses is None else index(max_collapses),
        None if wasserstein_tolerance is None else float(wasserstein_tolerance),
        index(relocation_steps),
    )
    if len(e)>1 and has_segment_intersections(v[e]):
        raise RuntimeError("CGAL transport output segments cross or overlap after float64 conversion")
    stats={"collapses":steps,"remaining_candidate_vertices":remaining,"stop_reason":reason}
    return v,e,isolated,source,stats
