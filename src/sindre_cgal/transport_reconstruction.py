"""二维带质量点集的最优传输图重建。"""
from operator import index

import numpy as np

from sindre_cgal.planar_segments import has_segment_intersections


def reconstruct_pointset_2d(
    points, *, masses=None, target_vertices=None, max_collapses=None,
    wasserstein_tolerance=None, relocation_steps=0, global_relocation_steps=0,
    random_sample_size=0, random_seed=None, use_flip=True, relevance=1.0,
):
    """返回 (vertices, edges, isolated, source_rows, stats)；可表示开放曲线、点和分支。

    points 为 (N,2) 的无序样本，masses 为可选正质量，同坐标质量相加。
    target_vertices、max_collapses、wasserstein_tolerance 至少给一个，首次满足条件即停止。
    目标顶点数指 CGAL 内部的候选顶点，不一定等于有效图顶点数。容差按坐标单位，
    是最优传输折叠的代价阈值，不是 Hausdorff 上界。relocation_steps 控制
    每次折叠后的原生拟合微调 (0–10)。global_relocation_steps 是折叠停止后独立
    CGAL 全图拟合的轮数 (0–10)，不计入折叠预算，也不延续折叠阶段的容差承诺。
    默认两种拟合都关闭。

    random_sample_size 为 0 时用默认完整优先队列，大于 0 时由 CGAL 抽取至多该数的
    候选（硬上限 10000；接近全部边时 CGAL 可用穷举）。random_seed 可选，仅用于
    抽样模式，作用域为本次调用的随机数生成器。随机抽样提前无可用候选不代表穷举无解。
    use_flip 控制折叠时的原生翻边。relevance 是无量纲的 CGAL 传输计划筛选因子，
    默认为 1，允许 [1e-12, 1e12]；较大的因子可过滤弱边，不是几何距离。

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
    if not isinstance(use_flip, (bool, np.bool_)):
        raise ValueError("use_flip must be a boolean")
    sample_size, global_steps = index(random_sample_size), index(global_relocation_steps)
    seed = None if random_seed is None else index(random_seed)
    if not 0 <= sample_size <= 10000 or not 0 <= global_steps <= 10:
        raise ValueError("Invalid transport sample size or global relocation count")
    if seed is not None and (sample_size == 0 or not 0 <= seed <= 2**32 - 1):
        raise ValueError("Invalid transport random seed: expected uint32 for random selection")
    v,e,isolated,source,steps,remaining,reason=_transport_reconstruction_2.reconstruct(
        xy,weights,None if target_vertices is None else index(target_vertices),
        None if max_collapses is None else index(max_collapses),
        None if wasserstein_tolerance is None else float(wasserstein_tolerance),
        index(relocation_steps), sample_size, bool(use_flip), float(relevance), global_steps, seed,
    )
    if len(e)>1 and has_segment_intersections(v[e]):
        raise RuntimeError("CGAL transport output segments cross or overlap after float64 conversion")
    stats={"collapses":steps,"remaining_candidate_vertices":remaining,"stop_reason":reason}
    return v,e,isolated,source,stats
