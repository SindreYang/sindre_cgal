"""带真实曲边及完整一维拓扑的二维 CGAL 包络。"""
from typing import NamedTuple

import numpy as np

from sindre_cgal.curved_sweep import _rows as _curves


class EnvelopeDiagram1(NamedTuple):
    """完整 x 分区，包括未覆盖及无界区间；端点事件单独记录。

    bounds[i] 是开区间的 x 左右界，可为 +/-inf。kinds 0/1/2/3
    分别是空区间、直线支持、圆的下半弧或上半弧。supports 对直线为
    (x0,y0,dx,dy)，对圆弧为 (cx,cy,r,NaN)，只在对应 bounds 内有效。
    圆弧不会以折线代替；内部精确，导出为 float64。区间与事件两组 CSR
    各自列出全部并列的原始输入行号。
    """

    bounds: np.ndarray
    kinds: np.ndarray
    supports: np.ndarray
    events: np.ndarray
    interval_offsets: np.ndarray
    interval_sources: np.ndarray
    event_offsets: np.ndarray
    event_sources: np.ndarray


def _lower(side):
    if not isinstance(side, str) or side not in ("lower", "upper"):
        raise ValueError("Expected 'lower' or 'upper'")
    return side == "lower"


def get_curved_envelope(segments=(), arcs=(), *, side="lower", x_monotone=False):
    """计算线段 (N,2,2) 与圆弧 (M,3,2) 的下/上包络。

    圆弧由起点、弧上一点、终点给出，来源按先线段、后圆弧编号。
    x_monotone=False 接受一般弧并由 CGAL 分解；True 校验每条输入
    自带 x-单调性，使用原生单调输入入口，不暗中改动几何。
    """
    from sindre_cgal import _curved_envelope_2

    return EnvelopeDiagram1(*_curved_envelope_2.envelope(
        *_curves(segments, arcs), _lower(side), bool(x_monotone),
    ))


def get_linear_envelope(primitives=(), *, side="lower"):
    """计算线性原语的包络，包括射线/直线真正无限的获胜区间。

    输入为 (N,5) 的 (种类, x0,y0,x1,y1)，种类 0/1/2 为有限线段/
    起自第一点经过第二点的射线/经过两点的直线。垂直线段产生事件；
    不接受没有有限极值定义的垂直无限直线与射线。
    """
    from sindre_cgal import _linear_envelope_2

    p = np.asarray(primitives, dtype=np.float64, order="C")
    if p.shape == (0,):
        p = p.reshape(0, 5)
    if p.ndim != 2 or p.shape[1] != 5:
        raise ValueError("Expected linear primitives with shape (N, 5)")
    return EnvelopeDiagram1(*_linear_envelope_2.envelope(p, _lower(side)))
