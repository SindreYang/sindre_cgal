"""精确二维圆核对象、圆弧/线段组合求交及局部纵向顺序。

原生交点对象可以无舍入地传给拆分、成员关系或比较。get_coordinates
是明确转为 NumPy float64 的边界；它不改变原生对象。
"""
from sindre_cgal import _circular_kernel_modes as _native

CircularPoint2 = _native.CircularPoint2
Circle2 = _native.Circle2
Line2 = _native.Line2
LineArc2 = _native.LineArc2
CircularArc2 = _native.CircularArc2


def intersect(first, second):
    """对支持的有界线段或圆弧组合求交，返回 (kind, exact_geometry, multiplicity)。

    点有原生重数；重合圆弧、线段保持精确对象，重数字段为零。
    """
    selectors = (
        (LineArc2, LineArc2, _native.meet_segments),
        (CircularArc2, Circle2, _native.meet_arc_circle),
        (CircularArc2, Line2, _native.meet_arc_line),
        (CircularArc2, LineArc2, _native.meet_arc_segment),
        (LineArc2, Circle2, _native.meet_segment_circle),
        (LineArc2, Line2, _native.meet_segment_line),
    )
    for a, b, native in selectors:
        if isinstance(first, a) and isinstance(second, b):
            return native(first, second)
        if isinstance(second, a) and isinstance(first, b):
            return native(second, first)
    raise ValueError("Unsupported pair of exact circular objects")


def get_monotone_arcs(arc, *, both_axes=False):
    """沿原生 x 极值切分弧；both_axes=True 再把 y 极值纳入。"""
    return arc.monotone(bool(both_axes))


def compare_y_at_x(point, arc):
    """给定 x 时点低于、等于或高于原生 x 单调弧。"""
    return _native.compare_y_at_x(point, arc)


def compare_y_to_right(first, second, intersection_point):
    """在同一精确交点正右侧比较两条 x 单调弧的局部高度。"""
    return _native.compare_y_to_right(first, second, intersection_point)
