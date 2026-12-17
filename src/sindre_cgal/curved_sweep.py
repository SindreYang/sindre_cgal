"""CGAL 原生二维圆弧和线段扫掠。"""
import numpy as np


def _rows(segments, arcs):
    segments = np.asarray(segments, dtype=np.float64, order="C")
    arcs = np.asarray(arcs, dtype=np.float64, order="C")
    if segments.shape == (0,):
        segments = segments.reshape(0, 2, 2)
    if arcs.shape == (0,):
        arcs = arcs.reshape(0, 3, 2)
    if segments.ndim != 3 or segments.shape[1:] != (2, 2):
        raise ValueError("Expected segments with shape (N, 2, 2)")
    if arcs.ndim != 3 or arcs.shape[1:] != (3, 2):
        raise ValueError("Expected circular arcs with shape (M, 3, 2)")
    return segments.reshape(-1, 4), arcs.reshape(-1, 6)


def curves_intersect(segments=(), arcs=(), *, include_shared_endpoints=False):
    """检查原生扫掠中是否相交；可将输入曲线仅共用端点也视为相交。

    每条弧使用按走向提供的起点、弧上一点、终点，不允许三点共线；
    原生从圆弧生成的单调分段不视为用户独立提交的曲线。
    """
    from sindre_cgal import _curved_sweep_2

    return _curved_sweep_2.intersects(*_rows(segments, arcs), bool(include_shared_endpoints))


def get_curve_intersection_events(segments=(), arcs=(), *, include_endpoints=False):
    """返回原生扫掠事件坐标 (K,2)，可包括所扫掠单调段的端点。"""
    from sindre_cgal import _curved_sweep_2

    return _curved_sweep_2.events(*_rows(segments, arcs), bool(include_endpoints))


def split_curves_at_intersections(segments=(), arcs=(), *, multiple_overlaps=False):
    """返回 (kind, geometry)，重叠原语可按入射次数保留，不生成折线。

    kind=0/±1 分别是直线段/逆时针或顺时针圆弧；geometry 每行为
    (x0,y0,x1,y1,cx,cy,r)，线段的最后 3 列为 NaN。圆弧保持 CGAL
    原始二次代数几何直到转换为 float64 输出。
    """
    from sindre_cgal import _curved_sweep_2

    return _curved_sweep_2.split(*_rows(segments, arcs), bool(multiple_overlaps))
