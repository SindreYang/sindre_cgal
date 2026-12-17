"""二维规则/不规则向量场的有界流线追踪和原生自动布线。"""
from enum import IntEnum
from operator import index

import numpy as np


class StreamlineStop(IntEnum):
    """沿种子每个方向的停止原因。"""

    NOT_REQUESTED = 0
    BOUNDARY = 1
    STAGNANT = 2
    STEP_LIMIT = 3
    NEAR_CLOSED = 4
    ALREADY_TRACED = 5


def _regular_grid(field, origin, spacing):
    """解析规则场的 numpy 行序；世界边界由 C++ 检验。"""
    grid = np.asarray(field, dtype=np.float64, order="C")
    if grid.ndim != 3 or grid.shape[2] != 2 or min(grid.shape[:2]) < 2:
        raise ValueError("Expected a vector grid with shape (ny, nx, 2), ny,nx >= 2")
    o, s = np.asarray(origin, dtype=np.float64), np.asarray(spacing, dtype=np.float64)
    if o.shape != (2,) or s.shape != (2,):
        raise ValueError("Expected origin and spacing with two coordinates")
    return grid, o, s


def _xy(rows, label):
    """校验二维数组，包括显式的 (0,2) 空种子数组。"""
    points = np.asarray(rows, dtype=np.float64, order="C")
    if points.ndim != 2 or points.shape[1] != 2:
        raise ValueError(f"Expected {label} with shape (N, 2)")
    return points


def _method(integrator):
    """用名称明确选择原生积分器，默认保持 RK2。"""
    if not isinstance(integrator, str) or integrator not in ("rk2", "euler"):
        raise ValueError("Expected integrator: rk2 or euler")
    return 1 if integrator == "euler" else 0


def _trace_options(direction, max_steps):
    """解析方向和每个方向的步数上限。"""
    modes = {"backward": 1, "forward": 2, "both": 3}
    if not isinstance(direction, str) or direction not in modes:
        raise ValueError("Expected direction: backward, forward or both")
    count = index(max_steps)
    if not 0 < count <= np.iinfo(np.int32).max:
        raise ValueError("Expected positive int32 max_steps")
    return modes[direction], count


def _curves(points, offsets):
    """按本次原生输出的边界拆分折线。"""
    return [points[a:b] for a, b in zip(offsets[:-1], offsets[1:])]


def trace_streamlines(field, seeds, *, origin=(0, 0), spacing=(1, 1), step=None,
                      max_steps=1024, direction="both", integrator="rk2"):
    """从种子追踪流线，返回 (list_of_polylines, stop_codes)。

    field 形状为 (ny,nx,2)；field[j,i] 位于 origin+(i*dx,j*dy)，
    坐标和种子均按 x,y，spacing=(dx,dy)。双线性插值后归一化矢量，
    默认用 CGAL Runge–Kutta 中点步进；也可显式选择原生 integrator="euler"。
    step 为世界坐标近似弧长，不是物理时间，
    默认最小网格间距的四分之一。max_steps 是每个方向的硬上限。

    折线按流动方向排序且保留种子；零场只返回种子。边界试步裁到矩形。
    stop_codes 的两列依次为逆向、正向，含义见 StreamlineStop。
    近闭合是返回种子附近且切向同向的数值判据，不强行接合端点；
    双向追踪只保留一次这样的回环。不自动布置种子或填充整个场。
    """
    from sindre_cgal import _streamline_tracing

    grid, o, s = _regular_grid(field, origin, spacing)
    q = _xy(seeds, "seed coordinates")
    way, count = _trace_options(direction, max_steps)
    step = float(s.min() * .25 if step is None else step)
    points, offsets, codes = _streamline_tracing.trace(
        grid.reshape(grid.shape[0], -1), grid.shape[1], q, o, s,
        step, count, way, _method(integrator),
    )
    return _curves(points, offsets), codes


def trace_irregular_streamlines(sample_points, vectors, seeds, *, step, max_steps=1024,
                                direction="both", integrator="rk2"):
    """对散布在平面的 3–250,000 个采样点追踪流线，返回 (折线列表, 两列停因)。

    CGAL Triangular_field_2 在 Delaunay 三角形里按面积计算重心权重，再插值
    给定的向量并归一化。域为采样点凸包，域外种子、同坐标、共线或数值塌缩
    的采样会被拒绝。不填补凹域或孔洞。step 使用世界坐标单位，必须主动指定。
    """
    from sindre_cgal import _streamline_tracing

    way, count = _trace_options(direction, max_steps)
    points, offsets, codes = _streamline_tracing.trace_irregular(
        _xy(sample_points, "sample points"), _xy(vectors, "sample vectors"),
        _xy(seeds, "seed coordinates"), float(step), count, way, _method(integrator),
    )
    return _curves(points, offsets), codes


def place_streamlines(field, *, separation, saturation_ratio=1.6, step=None,
                      sample_points=None, origin=(0, 0), spacing=(1, 1),
                      integrator="rk2", max_trials=1_000_000):
    """自动布线，返回 CGAL Stream_lines_2 在向量场中的 2D 折线列表。

    CGAL 以最远空圆逐步选择种子。separation 是世界坐标中的全局间隔，
    saturation_ratio (1–64) 独立控制允许接纳种子的空圆阈值，阈值为两者之积。
    这两个参数不是任意点间严格最小距离，也不是局部可变的密度。
    规则网格与 trace_streamlines 一样。传 sample_points 时 field 为每个散点的
    二维向量，域为点集凸包，不再使用 origin/spacing；不允许指定其他原点/网格间距。

    默认 RK2。规则场默认步长为最小网格间距的 1/4（并按全局间隔限制），散点场
    默认为间隔的 1/8。每场最多 250,000 个网格节点/散点；为兼容原生整数边框
    采样，间隔乘饱和比不能小于最长尺度的 1/4096，步长也受稳定量级限制。
    max_trials 是原生积分试步的硬上限 (1–1,000,000)，超额则报错不返回部分结果。
    全零场或候选均不满足阈值时返回空列表，不输出单点或虚构的线。
    """
    from sindre_cgal import _streamline_tracing

    separation, ratio, method = float(separation), float(saturation_ratio), _method(integrator)
    trials = index(max_trials)
    if not 1 <= trials <= 1_000_000:
        raise ValueError("Native streamline layout requires max_trials between 1 and 1,000,000")
    if sample_points is None:
        grid, o, s = _regular_grid(field, origin, spacing)
        size = min(s.min() * .25, separation * .25) if step is None else float(step)
        output = _streamline_tracing.place_regular(
            grid.reshape(grid.shape[0], -1), grid.shape[1], o, s, separation, ratio, size, trials, method,
        )
    else:
        if not np.array_equal(origin, [0, 0]) or not np.array_equal(spacing, [1, 1]):
            raise ValueError("origin/spacing only apply to regular grids")
        size = separation * .125 if step is None else float(step)
        output = _streamline_tracing.place_irregular(
            _xy(sample_points, "sample points"), _xy(field, "sample vectors"),
            separation, ratio, size, trials, method,
        )
    return _curves(*output)
