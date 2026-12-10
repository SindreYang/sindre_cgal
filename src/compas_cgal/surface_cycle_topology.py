"""闭曲面上的网格边环拓扑查询。"""

from operator import index

import numpy as np

from compas_cgal._mesh_query import _query_mesh_arrays


class SurfaceCycleTopology:
    """复用单个连通、闭合、定向流形三角网格的拓扑索引。

    输入 (N,3) 坐标及 (M,3) 面索引。拒绝开口、不一致绕序、退化面、
    孤立点、非流形顶点与多个连通分量。算法依据抽象网格粘接关系，
    不检查远处面在三维空间的相交。不会修改输入。

    这是沿网格边的同伦和环查询，不是可穿过三角面内部的连续测地线。
    """

    def __init__(self, vertices, faces):
        from compas_cgal import _surface_cycle_topology

        self._topology = _surface_cycle_topology.SurfaceCycleTopology(
            *_query_mesh_arrays((vertices, faces)),
        )

    def is_contractible(self, cycle):
        """检测闭合边路径能否在网格曲面上连续收缩到一点。

        cycle 是原顶点行号的一维整数数组，末项必须重复首项。
        相邻顶点须以边相连；允许折返与重复经过边，单顶点是常值环。
        """
        a = np.asarray(cycle)
        if (a.ndim != 1 or not a.size or a.dtype.kind not in "iu"
                or a.min() < 0 or a.max() > np.iinfo(np.int32).max):
            raise ValueError("Expected a nonempty one-dimensional integer vertex cycle")
        return self._topology.is_contractible(np.asarray(a, dtype=np.int32, order="C"))

    def get_shortest_noncontractible_cycle(self, *, base_vertex=None):
        """返回边数最少的不可收缩环（原顶点行号，首尾相同）。

        可指定 base_vertex 作为起点和终点，默认在整个网格中搜索。
        不存在不可收缩环（例如球面）则返回空 int32 数组。
        """
        if base_vertex is None:
            base = -1
        else:
            base = index(base_vertex)
            if isinstance(base_vertex, (bool, np.bool_)) or not 0 <= base <= np.iinfo(np.int32).max:
                raise ValueError("Invalid base vertex ID")
        return self._topology.shortest(base)
