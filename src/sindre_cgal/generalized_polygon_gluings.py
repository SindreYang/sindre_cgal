"""允许扭转的抽象多边形粘接与定向性。"""
from typing import NamedTuple

import numpy as np

from sindre_cgal.polygon_gluings import _indices


class GeneralizedPolygonTopology(NamedTuple):
    """保持原始侧边号的商曲面拓扑和定向分类。"""

    halfedges: np.ndarray
    components: np.ndarray
    boundary_offsets: np.ndarray
    boundary_steps: np.ndarray
    boundary_components: np.ndarray


def analyze_generalized_polygon_gluings(side_counts, pairings=None, *, same_direction=False):
    """以 CGAL 广义映射粘接多边形，返回可定向性与曲面分类。

    多边形各边按输入片顺序展平并编号，每片至少三边；pairings 为 (N,2)
    且每条边最多用一次。same_direction 为单个布尔或每对布尔值：
    False 把起点接对边终点；True 把起点接对边起点。不同片取反方向
    可能让局部同向粘接仍可定向，故按整片邻接和原生 dart 测试。
    不使用坐标、几何焊接或三维嵌入。

    halfedges 每行为 (start_vertex,end_vertex,edge,face,component,twin,next,same)
    且按原边号排列。twin/same 在未配边为 -1。components 每行为
    (V,E,F,B,chi,orientable,genus,crosscaps)，可定向时 crosscaps=0，
    不可定向时 genus=-1；chi 为 Euler 示性数。第 i 个边界环的 (边号,±1)
    见 boundary_steps[boundary_offsets[i]:boundary_offsets[i+1]]，分量为
    boundary_components[i]，+1 沿原边起点到终点，-1 反向。所有编号和
    分类为 int32。要求原生图、边界及顶点链接均通过检查。
    """
    from sindre_cgal import _generalized_polygon_gluings

    counts=_indices(side_counts,1)
    pairs=np.empty((0,2),dtype=np.int32) if pairings is None else _indices(pairings,2)
    if pairs.shape[1] != 2:
        raise ValueError("Expected side pairings with shape (N, 2)")
    flags=np.asarray(same_direction)
    if flags.dtype!=np.bool_ or flags.shape not in ((),(len(pairs),)):
        raise ValueError("Expected a boolean or one boolean flag per pairing")
    mask=np.require(np.broadcast_to(flags,(len(pairs),)),dtype=np.int32,requirements=("C","A"))
    return GeneralizedPolygonTopology(*_generalized_polygon_gluings.analyze(counts,pairs,mask))
