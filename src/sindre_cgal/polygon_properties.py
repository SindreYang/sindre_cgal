"""CGAL 多边形极值、循环相等和三维坐标平面投影查询。"""

import numpy as np

from .polygon_queries import PolygonProperties


def _request(points, projection, *, projected=False):
    """校验坐标维度；三维输入始终交给原生 CGAL 投影 traits。"""
    if projection is None:
        if projected:
            raise ValueError("An explicit projection (xy, xz or yz) is required")
        mode = 0
    elif isinstance(projection, str) and projection in ("xy", "xz", "yz"):
        mode = ("xy", "xz", "yz").index(projection) + 1
    else:
        raise ValueError("projection must be xy, xz or yz")
    columns = 3 if mode else 2
    a = np.asarray(points)
    if a.ndim != 2 or a.shape[1] != columns or a.dtype.kind not in "iuf":
        raise ValueError(f"Expected real (N,{columns}) coordinate rows")
    return np.asarray(a, dtype=np.float64, order="C"), mode


def get_polygon_extreme_indices(ring, *, projection=None):
    """返回左、右、顶、底四个顶点的原始输入行号（int64）。

    左右并列分别选第二轴最小/最大，顶底并列分别选第一轴最大/最小。
    相邻重复和重复首尾取第一行。至少给一个顶点，空输入拒绝。
    指定 xy、xz、yz 时读取三维坐标，在选定的平面上判断，不重写输入坐标。
    """
    from ._polygon_properties import extreme_indices

    rows, mode = _request(ring, projection)
    return extreme_indices(rows, mode).reshape(4)


def are_polygon_rings_cyclically_equal(first, second, *, projection=None):
    """比较闭环的有序顶点，仅允许循环改变起点，不反向也不容差匹配。

    相邻重复和重复首尾先忽略；不允许非相邻重复点造成多个同值起点。
    两个空序列相等。比较顶点序列而非区域，增删共线点会改变结果。
    三维投影只比较该平面的坐标；被忽略轴无需相同。
    """
    from ._polygon_properties import rings_equal

    a, mode = _request(first, projection)
    b, _ = _request(second, projection)
    return rings_equal(a, b, mode)


def get_projected_polygon_properties(ring, *, projection):
    """在 xy、xz 或 yz 平面计算三维环的简单性、凸性、有向面积与绕序。

    原生 EPECK 投影用选定两轴的顺序。不要求输入顶点共面，也不拟合平面。
    非简单投影的面积和绕序为 None；精确面积只在返回时转 float64。
    """
    from ._polygon_properties import projected_properties

    rows, mode = _request(ring, projection, projected=True)
    simple, convex, area, orientation = projected_properties(rows, mode)
    return PolygonProperties(simple, convex, area if simple else None, orientation if simple else None)


def classify_points_in_projected_polygon(ring, queries, *, projection, classification="bounded"):
    """在指定轴平面上对三维查询点分类；非简单/面积为零的投影不能分类。

    bounded 模式内 +1、边界 0、外 -1；oriented 模式另乘环绕序的符号。
    被忽略轴不改变结果，边界不使用浮点容差。
    """
    from ._polygon_properties import classify_projected

    if classification not in ("bounded", "oriented"):
        raise ValueError("classification must be bounded or oriented")
    rows, mode = _request(ring, projection, projected=True)
    q, _ = _request(queries, projection, projected=True)
    return classify_projected(rows, q, mode, classification == "oriented")
