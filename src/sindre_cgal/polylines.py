"""Polyline utilities using CGAL."""

from typing import List
from typing import Union

import numpy as np
from numpy.typing import NDArray

from sindre_cgal import _types_std  # noqa: F401  # type: ignore
from sindre_cgal._polylines import closest_points_on_polyline as _closest_points  # type: ignore
from sindre_cgal._polylines import simplify_polylines as _simplify  # type: ignore

PointsList = Union[List[List[float]], NDArray]


def simplify_polylines(polylines: List[PointsList], threshold: float) -> List[NDArray]:
    """Simplify multiple polylines using Douglas-Peucker algorithm.

    Simplification is performed in the XY plane only. For 3D polylines,
    Z coordinates are preserved but not considered in distance calculations.

    Parameters
    ----------
    polylines
        List of polylines. Each polyline is a sequence of 2D or 3D points.
    threshold
        Distance threshold for simplification. Higher values remove more points.

    Returns
    -------
    list of ndarray
        Simplified polylines as numpy arrays.

    Examples
    --------
    >>> polylines = [[[0, 0], [1, 0.01], [2, 0]], [[0, 0], [0, 1], [1, 1]]]
    >>> simplified = simplify_polylines(polylines, threshold=0.1)
    >>> len(simplified[0])  # First polyline simplified
    2
    >>> len(simplified[1])  # Second has corner, preserved
    3

    """
    if threshold < 0:
        raise ValueError("threshold must be non-negative")
    arrays = [np.asarray(p, dtype=np.float64) for p in polylines]
    return _simplify(arrays, threshold)


def simplify_polyline(polyline: PointsList, threshold: float) -> NDArray:
    """Simplify a single polyline using Douglas-Peucker algorithm.

    Simplification is performed in the XY plane only. For 3D polylines,
    Z coordinates are preserved but not considered in distance calculations.

    Parameters
    ----------
    polyline
        Sequence of 2D or 3D points.
    threshold
        Distance threshold for simplification.

    Returns
    -------
    ndarray
        Simplified polyline as numpy array.

    """
    result = simplify_polylines([polyline], threshold)
    return result[0]


def closest_points_on_polyline(query_points: PointsList, polyline: PointsList) -> NDArray:
    """Find closest points on a polyline for a batch of query points.

    Uses CGAL's AABB tree for efficient batch queries.

    Parameters
    ----------
    query_points
        Query points as Mx2 or Mx3 array.
    polyline
        Polyline as Nx2 or Nx3 array.

    Returns
    -------
    ndarray
        Closest points with shape (M, min(D_query, D_polyline)). Mixed 2D/3D
        input is supported by lifting 2D coordinates with z=0. A shaped
        empty (0, D_polyline) polyline returns zeros for compatibility.

    Raises
    ------
    ValueError
        If either input is not a two-column or three-column array of finite real coordinates.

    Examples
    --------
    >>> polyline = [[0, 0], [10, 0]]
    >>> queries = [[5, 5], [3, -2]]
    >>> closest = closest_points_on_polyline(queries, polyline)
    >>> closest[0]  # Closest to (5, 5) on horizontal line
    array([5., 0.])

    """
    queries = np.asarray(query_points)
    poly = np.asarray(polyline)
    for name, values in (("query_points", queries), ("polyline", poly)):
        if values.ndim != 2 or values.shape[1] not in (2, 3):
            raise ValueError(f"{name} must have shape (N, 2) or (N, 3)")
        if values.dtype.kind not in "biuf":
            raise ValueError(f"{name} must contain real numeric coordinates")
    return _closest_points(
        np.asarray(queries, dtype=np.float64, order="C"),
        np.asarray(poly, dtype=np.float64, order="C"),
    )


def simplify_planar_polylines(polylines, tolerance, *, closed=False, target_vertex_count=None):
    """联合简化 (Ni,2) 折线，保留端点、交会和不同折线的拓扑。

    closed 可以是一个布尔值或与折线等长的布尔列表。闭合线可传重复
    首点；返回环省略该重复点。输入批次次序不变，交点可能补入折线。
    tolerance 是输入坐标单位下的点到替代线段距离上限（不是双向
    Hausdorff 距离）。target_vertex_count 可选全网唯一顶点数目标，
    包含补入的交点、共享点只计一次；达到目标就停止。距离或拓扑
    限制可能使结果高于目标。实现与原有逐线 Douglas–Peucker 独立。
    """
    from ._planar_polyline_simplification import simplify

    lines = [np.asarray(line, dtype=np.float64, order="C") for line in polylines]
    if isinstance(closed, (bool, np.bool_)):
        flags = np.full(len(lines), closed, dtype=np.bool_)
    else:
        flags = np.asarray(closed)
        if flags.shape != (len(lines),) or (flags.size and flags.dtype.kind != "b"):
            raise ValueError("Expected one boolean closed flag per polyline")
    for i, line in enumerate(lines):
        if line.ndim != 2 or line.shape[1] != 2:
            raise ValueError("Expected finite Nx2 planar polylines")
        if flags[i] and len(line) >= 2 and np.array_equal(line[0], line[-1]):
            lines[i] = line[:-1]

    tolerance = float(tolerance)
    if not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError("Planar simplification tolerance must be finite and nonnegative")
    if target_vertex_count is not None and (
        isinstance(target_vertex_count, (bool, np.bool_))
        or not isinstance(target_vertex_count, (int, np.integer))
        or not 0 < target_vertex_count <= np.iinfo(np.int32).max
    ):
        raise ValueError("Expected a positive integer target_vertex_count in int32 range")
    if not lines:
        return []
    offsets = np.cumsum([0] + [len(line) for line in lines], dtype=np.int64)
    if offsets[-1] >= np.iinfo(np.int32).max:
        raise OverflowError("Polylines exceed the index limit")
    points, ranges = simplify(np.concatenate(lines), offsets.astype(np.int32), flags.astype(np.int32), tolerance, 0 if target_vertex_count is None else int(target_vertex_count))
    return [points[a:b].copy() for a, b in zip(ranges[:-1], ranges[1:])]


def is_frechet_distance_larger(left, right, threshold):
    """判定两条二维或三维有序折线的连续 Fréchet 距离是否大于给定阈值。"""
    from sindre_cgal import _frechet_distance

    return _frechet_distance.exceeds(
        np.asarray(left, dtype=np.float64, order="C"),
        np.asarray(right, dtype=np.float64, order="C"),
        threshold,
    )


def get_frechet_distance_interval(left, right, *, error):
    """返回包含连续 Fréchet 距离的 [下界, 上界]，宽度不超过 error。

    error 和坐标采用同一长度单位、必须为正；空线不允许，单点允许。
    """
    from sindre_cgal import _frechet_distance

    return _frechet_distance.interval(
        np.asarray(left, dtype=np.float64, order="C"),
        np.asarray(right, dtype=np.float64, order="C"),
        error,
    )
