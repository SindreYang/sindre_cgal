"""平面 Theta 和 Yao 稀疏图。"""
from operator import index

import numpy as np

from sindre_cgal import _cone_graphs as _native


def _cone_arguments(cones, direction, exact):
    if not isinstance(exact, (bool, np.bool_)):
        raise TypeError("exact must be bool")
    cones = index(cones)
    upper = 64 if exact else 4096
    if not 2 <= cones <= upper:
        raise ValueError(f"Expected between 2 and {upper} cones")
    axis = np.asarray(direction, dtype=np.float64, order="C")
    if axis.shape != (2,):
        raise ValueError("Expected a two-component direction")
    if not np.isfinite(axis).all() or not axis.any():
        raise ValueError("Expected a finite nonzero plane direction")
    return cones, axis.reshape(1, 2)


def _exact_backend():
    from sindre_cgal import _cone_graphs_exact
    return _cone_graphs_exact


def get_cone_graph(points, *, method="theta", cones=6, direction=(1, 0),
                   selection="all", directed=False, exact=False):
    """返回原始点行号的边 (M, 2) 及其 float64 欧氏长度 (M,)。

    direction 为第一条锥边界方向，selection 选全部、偶数或奇数扇区。
    默认仍返回有序去重的无向边。directed=True 直接返回 CGAL 选择的
    源点到邻点的有向弧，不自动补反向弧。输入不能含重合点。
    exact=True 使用原生 CORE 代数根构造锥方向，按 float64 输入的精确值
    做几何比较；仅支持 2–64 个锥，不改变长度的 float64 返回类型。
    """
    if method not in ("theta", "yao"):
        raise ValueError("method must be theta or yao")
    subsets = {"even": 0, "odd": 1, "all": 2}
    if selection not in subsets:
        raise ValueError("selection must be all, even or odd")
    if not isinstance(directed, (bool, np.bool_)):
        raise TypeError("directed must be bool")
    cones, axis = _cone_arguments(cones, direction, exact)
    native = _exact_backend() if exact else _native
    return native.make_graph(
        np.asarray(points, dtype=np.float64, order="C"), cones, axis,
        subsets[selection], method == "yao", bool(directed),
    )


def get_cone_boundaries(cones, *, direction=(1, 0), exact=False, return_intervals=False):
    """从 direction 起按逆时针返回 CGAL 原生锥边界的单位方向 (N, 2)。

    默认使用近似三角函数构造。exact=True 使用代数根构造，但仍将坐标
    舍入为 float64。仅在 exact=True 时可用 return_intervals=True 额外
    返回 (N, 2, 2) 包围区间：最后一维依次为对应坐标的下界和上界。
    需要精确扇区归属时直接调用 get_cone_graph(exact=True)，勿按显式
    舍入后的方向重新判定边界。
    """
    if not isinstance(return_intervals, (bool, np.bool_)):
        raise TypeError("return_intervals must be bool")
    cones, axis = _cone_arguments(cones, direction, exact)
    if not exact:
        if return_intervals:
            raise ValueError("Cone intervals require exact=True")
        return _native.get_boundaries(cones, axis)
    directions, lower, upper = _exact_backend().get_boundaries(cones, axis)
    if return_intervals:
        return directions, np.stack((lower, upper), axis=-1)
    return directions
