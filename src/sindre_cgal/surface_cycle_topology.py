"""三角网格拓扑路径；不计算穿过面内部的连续测地线。"""

from collections.abc import Mapping
from operator import index

import numpy as np

from sindre_cgal._mesh_query import _query_mesh_arrays

_INDEX_MAX = np.iinfo(np.int32).max
_WALK_LIMIT = 1_000_000


def _path_rows(path, *, allow_empty=False):
    rows = np.asarray(path)
    if rows.shape == (0,) and allow_empty:
        return np.empty(0, dtype=np.int32)
    if (rows.ndim != 1 or not rows.size or rows.dtype.kind not in "iu"
            or rows.min() < 0 or rows.max() > _INDEX_MAX):
        raise ValueError("Expected a nonempty one-dimensional integer vertex path")
    return np.asarray(rows, dtype=np.int32, order="C")


def _bounded_int(value, lower, upper, name):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"Invalid {name}")
    result = index(value)
    if not lower <= result <= upper:
        raise ValueError(f"Invalid {name}")
    return result


class SurfacePath:
    """同一网格上的可编辑 CGAL 边路径；使用 SurfaceCycleTopology.make_path 创建。"""

    def __init__(self, native):
        self._native = native

    def get_vertices(self):
        """返回原顶点行号的副本；空路径没有任何行，闭合路径最后一行重复首行。"""
        return self._native.vertices()

    def append(self, vertex):
        """从当前末端添加一条网格边；空路径可先添加起点。"""
        self._native.append(_bounded_int(vertex, 0, _INDEX_MAX, "vertex"))

    def extend(self, other):
        """拼接同网格且起点等于当前末端的连续路径，不修改被拼接路径。"""
        self._native.extend(other._native)

    def reverse(self):
        """原地反转路径方向，不改变三维网格。"""
        self._native.reverse()

    def clear(self):
        """移除路径边和起点，不销毁持有的网格。"""
        self._native.clear()

    def is_closed(self):
        """判断路径首尾是否同点；单点恒等路径为闭合。"""
        return self._native.is_closed()

    def is_simple(self):
        """判断路径本身是否重复使用边或顶点，闭环首尾重复除外。"""
        return self._native.is_simple()


class SurfaceCycleTopology:
    """复用单个连通的定向流形三角网格拓扑。

    默认拒绝开口；allow_boundary=True 可在带边界的曲面上做拓扑同伦检查。
    加权、边宽和面宽仍只对闭合曲面开放。拒绝不一致绕序、退化面、孤立点、
    非流形顶点或多个连通分量。算法依据抽象网格粘接，不检查空间自交。
    """

    def __init__(self, vertices, faces, *, allow_boundary=False):
        from sindre_cgal import _surface_cycle_topology

        if not isinstance(allow_boundary, (bool, np.bool_)):
            raise TypeError("allow_boundary must be boolean")
        self._topology = _surface_cycle_topology.SurfaceCycleTopology(
            *_query_mesh_arrays((vertices, faces)), bool(allow_boundary),
        )

    def make_path(self, vertices=()):
        """构造可追加、拼接和反转的原生路径，保持其所属网格的生命周期。"""
        return SurfacePath(self._topology.make_path(_path_rows(vertices, allow_empty=True)))

    def is_contractible(self, cycle):
        """判断闭合边路径能否连续收缩到一点，允许折返与重复经过边。"""
        if isinstance(cycle, SurfacePath):
            return self._topology.contractible_path(cycle._native)
        return self._topology.is_contractible(_path_rows(cycle))

    def are_freely_homotopic(self, first, second):
        """在不固定起点的前提下判断两个闭合有向路径是否同伦。"""
        a = first if isinstance(first, SurfacePath) else self.make_path(first)
        b = second if isinstance(second, SurfacePath) else self.make_path(second)
        return self._topology.freely_homotopic(a._native, b._native)

    def are_homotopic_with_fixed_endpoints(self, first, second):
        """判断同起点同终点的两个边路径能否保持端点不动地互相变换。"""
        a = first if isinstance(first, SurfacePath) else self.make_path(first)
        b = second if isinstance(second, SurfacePath) else self.make_path(second)
        return self._topology.fixed_homotopic(a._native, b._native)

    def is_homotopic_to_simple_cycle(self, cycle):
        """判断闭合路径的同伦类能否由简单环表示，不要求当前路径已简单。"""
        path = cycle if isinstance(cycle, SurfacePath) else self.make_path(cycle)
        return self._topology.homotopic_simple(path._native)

    def get_shortest_noncontractible_cycle(self, *, base_vertex=None, weights=None, return_cost=False):
        """返回不可收缩环的原顶点行，首尾相同；不存在时返回空数组。

        weights=None 按边数；'euclidean' 按原生边长；可传 {(a,b): 正权重}
        为每条无向网格边给出唯一权重。可固定 base_vertex 或全局搜索。
        return_cost=True 同时返回成本，不存在环时成本为零。
        """
        base = -1 if base_vertex is None else _bounded_int(base_vertex, 0, _INDEX_MAX, "base vertex ID")
        if weights is None:
            rows = self._topology.shortest(base)
            cost = max(0, len(rows)-1)
        elif isinstance(weights, str):
            if weights != "euclidean":
                raise ValueError("Expected None, euclidean or one positive weight per edge")
            rows, cost = self._topology.weighted(base, np.empty((0, 2), dtype=np.int32), np.empty(0), True)
        elif isinstance(weights, Mapping):
            pairs, values = [], []
            for (a, b), value in weights.items():
                pairs.append((_bounded_int(a, 0, _INDEX_MAX, "edge endpoint"), _bounded_int(b, 0, _INDEX_MAX, "edge endpoint")))
                values.append(value)
            rows, cost = self._topology.weighted(
                base, np.asarray(pairs, dtype=np.int32).reshape(-1, 2), np.asarray(values, dtype=np.float64), False,
            )
        else:
            raise ValueError("Expected None, euclidean or one positive weight per edge")
        return (rows, cost) if return_cost else rows

    def get_face_width_cycle(self):
        """返回面宽对应的 (原顶点行, 原面行) 圆周序列；无不可缩环时为空。"""
        return self._topology.face_width()

    def get_random_walk(self, steps, *, seed=0):
        """生成指定步数的原生随机边路径，不强制闭合；种子不影响全局随机状态。"""
        length = _bounded_int(steps, 1, _WALK_LIMIT, "random walk length")
        seed = _bounded_int(seed, 0, 2**32 - 1, "seed")
        return self._topology.random_walk(length, False, seed, length)

    def get_random_closed_walk(self, minimum_steps, *, seed=0, max_steps=None):
        """生成至少 minimum_steps 的闭游走，允许重复边；到达上限仍未闭合会报错。"""
        length = _bounded_int(minimum_steps, 1, _WALK_LIMIT, "minimum random walk length")
        seed = _bounded_int(seed, 0, 2**32 - 1, "seed")
        cap = min(_WALK_LIMIT, length + 100_000) if max_steps is None else _bounded_int(max_steps, length, _WALK_LIMIT, "maximum random walk length")
        return self._topology.random_walk(length, True, seed, cap)
