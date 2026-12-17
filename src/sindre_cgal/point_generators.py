"""NumPy 点阵和随机几何采样，随机入口只使用调用级 CGAL 种子。"""
from operator import index

import numpy as np

from sindre_cgal import _point_generators as _native


def _int(value, minimum, maximum, name):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be an integer")
    n = index(value)
    if not minimum <= n <= maximum:
        raise ValueError(f"{name} is outside the supported range")
    return n


def _count(value):
    return _int(value, 0, 2_000_000, "count")


def _seed(value):
    return _int(value, 0, 2**32 - 1, "seed")


def _coordinates(value, dim=None):
    src = np.asarray(value, dtype=np.float64, order="C")
    if src.ndim != 2 or (dim is not None and src.shape[1] != dim):
        raise ValueError("Invalid point coordinate shape")
    return src


def get_random_points(count, *, dimension=3, domain="cube", size=1., seed=0):
    """返回以原点为中心的原生随机样点。

    cube 是 [-size,size] 的任意维盒（二维也可用 square），ball 是球体内部
    （disc 仅二维），sphere 是球面（circle 仅二维），square_boundary 仅二维。
    size 以输入空间单位表示半边长或半径；不改全局 RNG。
    """
    d = _int(dimension, 1, 32, "dimension")
    if ((domain in {"square", "disc", "circle", "square_boundary"} and d != 2)
            or domain not in {"cube", "square", "ball", "disc", "sphere", "circle", "square_boundary"}):
        raise ValueError("Domain is not supported in the selected dimension")
    kind = {"cube": 0, "square": 0, "ball": 1, "disc": 1, "sphere": 2, "circle": 2, "square_boundary": 3}
    return _native.shape(_count(count), d, kind[domain], float(size), _seed(seed))


def get_regular_grid(count, *, dimension=3, half_extent=1.):
    """在原生规则网格按 CGAL 顺序取前 count 点，单点位于最小角。"""
    return _native.grid(_count(count), _int(dimension, 1, 24, "dimension"), float(half_extent))


def get_segment_points(endpoints, count, *, regular=False, seed=0):
    """二维/三维段随机点；二维可选等间隔，含端点且不改变原数组。"""
    src = _coordinates(endpoints)
    if src.shape[0] != 2 or src.shape[1] not in (2, 3) or (regular and src.shape[1] != 2):
        raise ValueError("Expected two valid endpoints, with regular points only in 2D")
    return _native.segment(src, _count(count), bool(regular), _seed(seed))


def get_random_polygon(count, *, mode="simple", radius=1., seed=0):
    """原生二维凸点集、简单多边形或圆盘样本凸包。

    仅 disc_hull 返回点数可小于输入 count；凸点集半幅为 radius，
    simple 和 disc_hull 的输入样点来自 radius 圆盘。
    """
    kinds = {"convex": 0, "simple": 1, "disc_hull": 2}
    if mode not in kinds:
        raise ValueError("Unknown polygon mode")
    return _native.polygon(_count(count), float(radius), kinds[mode], _seed(seed))


def get_perturbed_points(points, x_epsilon, y_epsilon=None, *, seed=0):
    """以各轴半宽独立扰动二维点，保留原行顺序。"""
    x = float(x_epsilon)
    return _native.perturb(_coordinates(points, 2), x, x if y_epsilon is None else float(y_epsilon), _seed(seed))


def get_random_selection(points, count, *, seed=0):
    """有放回抽取输入行，返回 (selected, indices)。"""
    rows = np.asarray(points)
    if rows.ndim == 0:
        raise ValueError("Expected rows to choose from")
    ids = _native.choose(_int(len(rows), 1, 2_000_000, "input rows"), _count(count), _seed(seed))
    return rows[ids], ids


def get_random_collinear_points(points, count, *, seed=0):
    """二维各样点在两随机输入点的连线上，两点可相同。"""
    return _native.collinear(_coordinates(points, 2), _count(count), _seed(seed))
