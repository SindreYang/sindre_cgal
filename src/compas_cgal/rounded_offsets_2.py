"""CGAL 原生有界近似圆盘偏移；直接返回有向圆弧和线段。"""
from typing import NamedTuple

import numpy as np

from compas_cgal.planar_polygons import _regions


class RoundedOffsetLoop(NamedTuple):
    """环由统一的有向边数据表示。

    kinds[i] 为 0=直线，+1=逆时针圆弧，-1=顺时针圆弧。
    curves 每行 (sx,sy,tx,ty,cx,cy,r)，直线没有圆心和半径，以 NaN 表示。
    """

    kinds: np.ndarray
    curves: np.ndarray


def _run(rings, radius, error_bound, inset):
    from compas_cgal import _rounded_offsets_2

    raw = _rounded_offsets_2.offset(_regions([rings])[0], float(radius), float(error_bound), inset)
    return [[RoundedOffsetLoop(*loop) for loop in component] for component in raw]


def approximated_disk_offset(polygon, radius, *, error_bound):
    """用 CGAL 有误差界的圆盘偏移扩大 [外环, 孔, ...]，保留圆弧。

    正半径和 error_bound 均使用输入坐标单位；error_bound 必须为正且不大于半径。
    返回 [[外环, 孔, ...], ...]，外环逆时针、孔顺时针。输出是 CGAL 近似包络的线段/圆弧，
    不是理想偏移的精确解析结果，也不是直骨架偏移或折线采样。
    误差参数约束 CGAL 的构造；结果坐标还会转换成 float64，不保证无限精度。
    超出 CGAL 斜边长度/容差整数范围时请缩放坐标、半径和误差后再算。
    """
    return _run(polygon, radius, error_bound, False)


def approximated_disk_inset(ring, radius, *, error_bound):
    """用 CGAL 有误差界的圆盘内缩缩小无孔简单环；格式同圆盘偏移。

    可能返回多个分量，也可能为空；不支持对带孔多边形直接内缩。
    输入异常处理、容差尺度限制与 approximated_disk_offset 相同。
    """
    return _run([ring], radius, error_bound, True)
