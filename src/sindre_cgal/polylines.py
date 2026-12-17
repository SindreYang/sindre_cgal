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


def _planar_constraints(polylines, closed, protected_vertices):
    """展平约束输入并将保护编号对应到归一化的约束坐标。"""
    lines = [np.asarray(line, dtype=np.float64, order="C") for line in polylines]
    if isinstance(closed, (bool, np.bool_)):
        flags = np.full(len(lines), closed, dtype=np.bool_)
    else:
        flags = np.asarray(closed)
        if flags.shape != (len(lines),) or (flags.size and flags.dtype.kind != "b"):
            raise ValueError("Expected one boolean closed flag per polyline")
    fixed = [[] for _ in lines] if protected_vertices is None else list(protected_vertices)
    if len(fixed) != len(lines):
        raise ValueError("Expected protected vertex indices for each polyline")
    selected = []
    offsets = [0]
    for i, original in enumerate(lines):
        if original.ndim != 2 or original.shape[1] != 2:
            raise ValueError("Expected finite Nx2 planar polylines")
        repeated = bool(flags[i] and len(original) >= 2 and np.array_equal(original[0], original[-1]))
        line = original[:-1] if repeated else original
        ids = np.asarray(fixed[i])
        if (ids.ndim != 1 or (ids.size and (ids.dtype.kind not in "iu"
                or ids.min() < 0 or ids.max() >= len(original)))):
            raise ValueError("Invalid protected vertex index")
        selected.extend(offsets[-1] + (0 if repeated and row == len(line) else int(row)) for row in ids)
        offsets.append(offsets[-1]+len(line))
        lines[i] = line
    if offsets[-1] >= np.iinfo(np.int32).max:
        raise OverflowError("Polylines exceed the index limit")
    points = np.concatenate(lines) if lines else np.empty((0, 2), dtype=np.float64)
    return points, np.asarray(offsets, dtype=np.int32), flags.astype(np.int32), np.asarray(selected, dtype=np.int32)


class PlanarPolylineSimplifier:
    """用原生共享约束三角剖分连续简化，历史随同一对象保留。

    polylines/closed 采用联合简化的坐标格式。protected_vertices 是
    与折线等长的索引数组列表，索引按各原始折线排列；几何重合点共享
    保护标记。一次简化的历史默认供下一次原生代价计算，不重建网络。
    对象有可变状态，不应由线程并发更新。
    """

    def __init__(self, polylines, *, closed=False, protected_vertices=None):
        self._init(polylines, closed, protected_vertices, False)

    def _init(self, polylines, closed, protected_vertices, holed):
        from ._planar_polyline_simplification import PlanarPolylineSimplifier as Native

        packed = _planar_constraints(polylines, closed, protected_vertices)
        self._state = Native(*packed, holed)
        self._count = len(packed[2])

    @staticmethod
    def _split(state):
        points, ranges = state
        return [points[a:b].copy() for a, b in zip(ranges[:-1], ranges[1:])]

    def get_polylines(self):
        """返回当前拓扑简化后的折线或环，不重复闭环的首点。"""
        return self._split(self._state.get_geometry())

    def get_constraint_history(self):
        """读取 CGAL 当前保留的约束点序列，包含可用于重复简化的原点。"""
        return self._split(self._state.get_history())

    def simplify(self, tolerance, *, target_vertex_count=None, target_vertex_ratio=None,
                 constraint=None, cost="squared", hybrid_scale=1., keep_history=True):
        """简化所有约束或指定约束，返回当前全部折线。

        squared 的 tolerance 是长度；scaled/hybrid 直接使用相对代价
        上限（无单位）。hybrid_scale 是混合代价的距离上界，必须为正。
        相对代价需要不共线的真实输入。数量与比例针对全网唯一顶点，
        不计内部支撑点；任一终止条件成立即可停，无法突破拓扑约束。
        constraint 可指定原始折线编号；其它约束的现有顶点保留。
        keep_history=False 删除原生中未对应当前顶点的历史数据。
        """
        tolerance = float(tolerance)
        if not np.isfinite(tolerance) or tolerance < 0:
            raise ValueError("Planar simplification tolerance must be finite and nonnegative")
        if target_vertex_count is not None and (
            isinstance(target_vertex_count, (bool, np.bool_))
            or not isinstance(target_vertex_count, (int, np.integer))
            or not 0 < target_vertex_count <= np.iinfo(np.int32).max
        ):
            raise ValueError("Expected a positive integer target_vertex_count in int32 range")
        ratio = -1. if target_vertex_ratio is None else float(target_vertex_ratio)
        if target_vertex_ratio is not None and not 0 <= ratio <= 1:
            raise ValueError("target_vertex_ratio must be finite and in [0,1]")
        if constraint is not None and (
                isinstance(constraint, (bool, np.bool_))
                or not isinstance(constraint, (int, np.integer))
                or not 0 <= constraint < self._count):
            raise ValueError("Invalid constraint index")
        costs = {"squared": 0, "scaled": 1, "hybrid": 2}
        if not isinstance(cost, str) or cost not in costs:
            raise ValueError("Unknown planar polyline cost")
        scale = float(hybrid_scale)
        if cost == "hybrid" and (not np.isfinite(scale) or scale <= 0):
            raise ValueError("hybrid_scale must be finite and positive")
        if not isinstance(keep_history, (bool, np.bool_)):
            raise TypeError("keep_history must be boolean")
        self._state.simplify(tolerance, 0 if target_vertex_count is None else int(target_vertex_count),
                             ratio, -1 if constraint is None else int(constraint), costs[cost], scale,
                             bool(keep_history))
        return self.get_polylines()


def simplify_planar_polylines(polylines, tolerance, *, closed=False, target_vertex_count=None,
                              target_vertex_ratio=None, constraint=None, cost="squared",
                              hybrid_scale=1., protected_vertices=None):
    """联合简化 (Ni,2) 折线，保留端点、交会及不同折线的拓扑。

    closed 是一个布尔值或与折线等长的布尔列表。闭合线可传重复
    首点；返回环省略该重复点。输入批次次序不变，交点可能补入折线。
    默认 tolerance 为距离 CGAL 约束网替代线段的上限，并非 Hausdorff
    距离。新增的代价、终止及选择参数见 PlanarPolylineSimplifier.simplify。
    """
    state = PlanarPolylineSimplifier(polylines, closed=closed, protected_vertices=protected_vertices)
    return state.simplify(tolerance, target_vertex_count=target_vertex_count, target_vertex_ratio=target_vertex_ratio,
                          constraint=constraint, cost=cost, hybrid_scale=hybrid_scale, keep_history=False)


def simplify_planar_polygon_with_holes(polygon, tolerance, *, target_vertex_count=None,
                                       target_vertex_ratio=None, cost="squared", hybrid_scale=1.,
                                       protected_vertices=None):
    """简化 [外环,孔,...]，保持每个孔与外环的关联；不接受无效面域。"""
    state = PlanarPolylineSimplifier.__new__(PlanarPolylineSimplifier)
    state._init(polygon, True, protected_vertices, True)
    return state.simplify(tolerance, target_vertex_count=target_vertex_count,
                          target_vertex_ratio=target_vertex_ratio, cost=cost, hybrid_scale=hybrid_scale,
                          keep_history=False)


def _frechet_array(values):
    p=np.asarray(values,dtype=np.float64,order="C")
    if p.ndim!=2 or len(p)==0 or not np.isfinite(p).all():
        raise ValueError("Expected a nonempty finite polyline coordinate array")
    return p


def _frechet_backend(a,b):
    if a.shape[1]!=b.shape[1]:
        raise ValueError("Frechet polylines must use the same coordinate dimension")
    if a.shape[1] in (2,3):
        from sindre_cgal import _frechet_distance

        return _frechet_distance
    if a.shape[1] in (4,5,6):
        from sindre_cgal import _frechet_nd

        return _frechet_nd
    raise ValueError("Supported Frechet dimensions are 2 through 6")


def is_frechet_distance_larger(left,right,threshold):
    """判定两条 2 至 6 维有序折线的连续 Fréchet 距离是否大于阈值。"""
    a,b=_frechet_array(left),_frechet_array(right)
    return _frechet_backend(a,b).exceeds(a,b,threshold)


def get_frechet_distance_interval(left,right,*,error):
    """返回包含连续 Fréchet 距离的 [下界, 上界]，宽度不超过 error。

    允许 2 至 6 维折线，单点成立。error 和坐标采用同一长度单位、
    必须为正；接近浮点分辨率时应重缩放坐标或增大 error。
    """
    a,b=_frechet_array(left),_frechet_array(right)
    return _frechet_backend(a,b).interval(a,b,error)


class FrechetCurveIndex:
    """可重复查询的 CGAL 序贯 Fréchet 邻居索引。

    每条折线为非空 (N,D)，D 为 2、3 或 4。内置索引保留原始行号及
    重复曲线，单点按精确顶点距离处理。输入数据在构造后可以安全修改。
    """

    def __init__(self, curves):
        from sindre_cgal import _frechet_neighbors

        rows=[_frechet_array(curve) for curve in curves]
        self._dimension=rows[0].shape[1] if rows else None
        if not rows:
            self._native=None
            return
        if self._dimension not in (2,3,4) or any(p.shape[1]!=self._dimension for p in rows):
            raise ValueError("FrechetCurveIndex requires a uniform dimension of 2, 3 or 4")
        index_type={2:_frechet_neighbors.CurveIndex2,3:_frechet_neighbors.CurveIndex3,4:_frechet_neighbors.CurveIndex4}
        self._native=index_type[self._dimension](rows)

    def get_close_curves(self, query, threshold):
        """返回距离 ≤ threshold 的原始曲线编号（升序），包含阈值等号。"""
        p=_frechet_array(query)
        d=p.shape[1]
        distance=float(threshold)
        if d not in (2,3,4) or (self._dimension is not None and d!=self._dimension):
            raise ValueError("Query dimension does not match the Frechet index")
        if not np.isfinite(distance) or distance<0.0:
            raise ValueError("Frechet threshold must be finite and nonnegative")
        if self._native is None:
            return np.empty(0,dtype=np.int32)
        return self._native.get_close_curves(p,distance)
