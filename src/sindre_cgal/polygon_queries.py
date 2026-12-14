"""CGAL Polygon_2 无孔闭环的属性检验和点侧分类。"""

from typing import NamedTuple

import numpy as np


class PolygonProperties(NamedTuple):
    """二维闭环简单性、凸性、有向面积与方向。"""

    is_simple: bool
    is_convex: bool
    signed_area: float | None
    orientation: int | None


def _xy(rows):
    array = np.asarray(rows)
    if array.ndim != 2 or array.shape[1] != 2 or array.dtype.kind not in "iuf":
        raise ValueError("Expected real (N,2) coordinate rows")
    return np.asarray(array, dtype=np.float64, order="C")


def get_polygon_properties(ring):
    """返回无孔二维闭环属性；内部使用 CGAL 精确算术。

    相邻重复点和重复首尾按现有轮廓输入约定移除；至少剩余三点。
    非简单环的凸性为 False，而面积、方向未定义（None）。
    简单环的方向以 +1 表示逆时针、-1 表示顺时针，有向面积转换为 float64；
    若转换溢出或将非零面积下溢为零则抛 OverflowError。
    """
    from ._polygon_queries import properties

    simple, convex, area, orientation = properties(_xy(ring))
    return PolygonProperties(simple, convex, area if simple else None, orientation if simple else None)


def classify_points_in_polygon(ring, queries, *, classification="bounded"):
    """对简单无孔闭环批量分类；原查询行序返回内 +1、边界 0、外 -1。

    默认 ``bounded`` 不受绕序影响。选择 ``oriented`` 时，逆时针环的
    内部为正，顺时针环的外部为正，另一侧为负。两种模式对边和顶点
    均返回 0，不用浮点容差扩大边界；非简单环不隐式修补。
    """
    from ._polygon_queries import classify

    if classification not in ("bounded", "oriented"):
        raise ValueError("classification must be bounded or oriented")
    return classify(_xy(ring), _xy(queries), oriented=classification == "oriented")
def get_convex_hull_indices_2(points):
    """返回二维点集凸包的原始行号，从字典序最小点逆时针排列。

    输入为有限实数 (N,2)，转 float64 后由 CGAL 精确判定。重复点
    取第一次出现的行号；不重复首点，不保留边上的非极点。空输入
    返回空数组，同点集返回一项，共线集只返回两端行号。
    """
    from ._polygon_queries import hull_indices

    return hull_indices(_xy(points))
