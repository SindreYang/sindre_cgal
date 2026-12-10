"""二维规则向量场的有界数值流线追踪。"""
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


def trace_streamlines(field, seeds, *, origin=(0, 0), spacing=(1, 1), step=None,
                      max_steps=1024, direction="both"):
    """从种子追踪流线，返回 (list_of_polylines, stop_codes)。

    field 形状为 (ny,nx,2)；field[j,i] 位于 origin+(i*dx,j*dy)，
    坐标和种子均按 x,y，spacing=(dx,dy)。双线性插值后归一化矢量，
    使用 CGAL Runge–Kutta 中点步进；step 为世界坐标近似弧长，不是物理时间，
    默认最小网格间距的四分之一。max_steps 是每个方向的硬上限。

    折线按流动方向排序且保留种子；零场只返回种子。边界试步裁到矩形。
    stop_codes 的两列依次为逆向、正向，含义见 StreamlineStop。
    近闭合是返回种子附近且切向同向的数值判据，不强行接合端点；
    双向追踪只保留一次这样的回环。不自动布置种子或填充整个场。
    """
    from compas_cgal import _streamline_tracing

    grid = np.asarray(field, dtype=np.float64, order="C")
    if grid.ndim != 3 or grid.shape[2] != 2 or min(grid.shape[:2]) < 2:
        raise ValueError("Expected a vector grid with shape (ny, nx, 2), ny,nx >= 2")
    q = np.asarray(seeds, dtype=np.float64, order="C")
    if q.ndim != 2 or q.shape[1] != 2:
        raise ValueError("Expected seed coordinates with shape (N, 2)")
    o, s = np.asarray(origin, dtype=np.float64), np.asarray(spacing, dtype=np.float64)
    if o.shape != (2,) or s.shape != (2,):
        raise ValueError("Expected origin and spacing with two coordinates")
    modes = {"backward": 1, "forward": 2, "both": 3}
    if not isinstance(direction, str) or direction not in modes:
        raise ValueError("Expected direction: backward, forward or both")
    max_steps = index(max_steps)
    if not 0 < max_steps <= np.iinfo(np.int32).max:
        raise ValueError("Expected positive int32 max_steps")
    step = float(s.min() * .25 if step is None else step)
    points, offsets, codes = _streamline_tracing.trace(
        grid.reshape(grid.shape[0], -1), grid.shape[1], q, o, s, step, max_steps, modes[direction],
    )
    return [points[a:b] for a, b in zip(offsets[:-1], offsets[1:])], codes
