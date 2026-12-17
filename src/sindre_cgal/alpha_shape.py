"""二维及三维点集 Alpha Shape，不等同于 Alpha Wrap 重建。"""

import operator
from enum import IntEnum

import numpy as np

__all__ = ["AlphaClassification", "AlphaTriangulation2D", "AlphaShape2D", "AlphaShape3D"]


class AlphaClassification(IntEnum):
    """CGAL 原生四种 Alpha 单纯形分类。"""

    EXTERIOR = 0
    SINGULAR = 1
    REGULAR = 2
    INTERIOR = 3


def _alpha_points(points, dimension):
    value = np.asarray(points)
    if value.ndim != 2 or value.shape[1] != dimension or value.dtype.kind not in "iuf":
        raise ValueError(f"Expected real (N,{dimension}) points")
    return np.asarray(value, dtype=np.float64, order="C")


def _alpha_simplex_indices(vertices, max_vertices):
    value = np.asarray(vertices)
    if (value.ndim != 2 or not 1 <= value.shape[1] <= max_vertices
            or value.dtype.kind not in "iu"
            or (value.size and (value.min() < 0 or value.max() >= np.iinfo(np.int32).max))):
        raise ValueError("Expected a simplex matrix with nonnegative int32 IDs")
    return np.asarray(value, dtype=np.int32, order="C")


class _AlphaSolidAnalysis:
    """直接查询原生实体连通分量和临界阈值，不从三角面猜测。"""

    def get_solid_component_count(self, alpha):
        """返回给定 alpha 的实体连通分量数；排除孤立边、面、点。"""
        return self._native.get_solid_component_count(float(alpha))

    def get_optimal_alpha(self, count=1):
        """查找符合原生实体分量条件的临界 alpha；没有可用结果时返回 None。"""
        if isinstance(count, (bool, np.bool_)):
            raise ValueError("Desired component count must be a positive integer")
        n = operator.index(count)
        if not 0 < n < np.iinfo(np.uint32).max:
            raise ValueError("Desired component count must be a positive uint32")
        return self._native.get_optimal_alpha(n)


class AlphaTriangulation2D:
    """保存能被二维 Alpha Shape 接收的原生 Delaunay/正则三角剖分。

    使用带 Alpha 顶点/面的专用 CGAL 类型，不接受三角形数组冒充剖分。
    weights 的含义与 AlphaShape2D 相同。输入会转换为独立原生状态。
    """

    def __init__(self, points, *, weights=None):
        p = _alpha_points(points, 2)
        self._weighted = weights is not None
        if weights is None:
            from ._alpha_shape_2 import AlphaTriangulation2

            self._native = AlphaTriangulation2(p)
        else:
            from ._weighted_alpha_shape_2 import WeightedAlphaTriangulation2

            w = np.asarray(weights)
            if w.shape != (len(p),) or w.dtype.kind not in "iuf":
                raise ValueError("Expected one real weight per planar point")
            self._native = WeightedAlphaTriangulation2(p, np.asarray(w, dtype=np.float64, order="C"))

    def get_triangulation(self):
        """返回原始点行号表示的有限三角面，不修改原生剖分。"""
        return self._native.get_triangulation()


class AlphaShape2D(_AlphaSolidAnalysis):
    """为 (N,2) 点集建立 Alpha Shape，可选同长度的有限幂权重。

    权重单位为坐标单位的平方；输入点不得重复，可见顶点不得共线。
    """

    def __init__(self, points, *, weights=None):
        P = np.asarray(points, dtype=np.float64, order="C")
        self._weighted = weights is not None
        if weights is None:
            from ._alpha_shape_2 import AlphaShape2

            self._native = AlphaShape2(P)
        else:
            from ._weighted_alpha_shape_2 import WeightedAlphaShape2

            w = np.asarray(weights, dtype=np.float64, order="C")
            if w.ndim != 1:
                raise ValueError("Expected a one-dimensional array of weights")
            self._native = WeightedAlphaShape2(P, w)

    def rebuild(self, points, *, weights=None):
        """用原生 make_alpha_shape 整体重建；重建失败时保留现有状态。"""
        p = _alpha_points(points, 2)
        if self._weighted:
            w = np.asarray(weights)
            if w.shape != (len(p),) or w.dtype.kind not in "iuf":
                raise ValueError("Expected one real weight per planar point")
            self._native.rebuild(p, np.asarray(w, dtype=np.float64, order="C"))
        elif weights is None:
            self._native.rebuild(p)
        else:
            raise ValueError("Rebuild cannot change weighted versus unweighted mode")

    def get_triangulation(self):
        """返回支撑剖分的有限三角面，可用于选择原生查询实体。"""
        return self._native.get_triangulation()

    def classify_points(self, points, alpha, *, regularized=False):
        """按 CGAL 四类枚举批量分类二维查询点。"""
        return self._native.classify_points(_alpha_points(points, 2), float(alpha), bool(regularized))

    def classify_simplices(self, vertices, alpha, *, regularized=False):
        """分类原剖分的点、边或面；每行是同一维数的原始输入顶点号。"""
        return self._native.classify_simplices(_alpha_simplex_indices(vertices, 3), float(alpha), bool(regularized))

    def get_spectrum_entry(self, alpha, *, method="lower_bound"):
        """精确比较临界值，返回其非负谱编号和 float64 预览；未找到则 None。"""
        return self._native.get_spectrum_entry(float(alpha), method)

    @classmethod
    def from_triangulation(cls, triangulation):
        """从同型原生剖分快照生成整个 Alpha 谱，不重新插入源坐标。

        拷贝原生拓扑及输入行号；原剖分仍可继续查询或用于其他实例。
        不接受面数组、约束剖分或未使用 Alpha 顶点/面类型的通用剖分。
        """
        if not isinstance(triangulation, AlphaTriangulation2D):
            raise TypeError("Expected an AlphaTriangulation2D native state")
        obj = cls.__new__(cls)
        obj._weighted = triangulation._weighted
        if obj._weighted:
            from ._weighted_alpha_shape_2 import WeightedAlphaShape2

            obj._native = WeightedAlphaShape2(triangulation._native)
        else:
            from ._alpha_shape_2 import AlphaShape2

            obj._native = AlphaShape2(triangulation._native)
        return obj

    def get_hidden_vertices(self):
        """返回未进入正则三角剖分的原始点行号；非加权时为空。"""
        return self._native.get_hidden_vertices()

    def get_shape(self, alpha, *, regularized=True):
        """返回 (faces, boundary_edges, singular_edges, isolated_vertices)。

        alpha 为非负平方半径，或加权模式的非负幂阈值。默认只保留有面
        的部分；regularized=False 同时返回无邻接面的边和可见孤立点。
        所有索引指向原点集。
        正常边界边与奇异边均为无向顶点索引对。
        """
        return self._native.get_shape(float(alpha), bool(regularized))

    def get_critical_alphas(self):
        """返回原生 Alpha 谱的 float64 近似值，用于选取尺度。"""
        return self._native.get_critical_alphas()


class AlphaShape3D(_AlphaSolidAnalysis):
    """为非共面的 (N,3) 点集建立可复用的三维 Alpha Shape。

    weights 为可选的 (N,) 有限幂权重，单位是坐标单位的平方。未提供时
    使用原有非加权模式；不同点不能有相同的 XYZ 坐标。
    """

    def __init__(self, points, *, weights=None):
        P = np.asarray(points, dtype=np.float64, order="C")
        if weights is None:
            from ._alpha_shape_3 import AlphaShape3

            self._native = AlphaShape3(P)
        else:
            from ._weighted_alpha_shape_3 import WeightedAlphaShape3

            w = np.asarray(weights, dtype=np.float64, order="C")
            if w.ndim != 1:
                raise ValueError("Expected a one-dimensional array of weights")
            self._native = WeightedAlphaShape3(P, w)

    def get_hidden_vertices(self):
        """返回被其他权重点遮蔽而未进入剖分的输入行号；非加权为空。"""
        return self._native.get_hidden_vertices()

    def get_shape(self, alpha, *, regularized=True):
        """返回体四面体、朝外边界面、奇异面、奇异边和孤立点索引。

        非加权 alpha 为非负平方半径；加权 alpha 为可带符号的幂阈值。
        所有索引指向原点集。默认只形成含体
        单元的部分，regularized=False 同时返回低维奇异分量。
        奇异面无方向，该算法不做补洞或制造级网格修复。
        """
        return self._native.get_shape(float(alpha), bool(regularized))

    def get_critical_alphas(self):
        """返回原生 Alpha 谱的 float64 近似值，用于选取尺度。"""
        return self._native.get_critical_alphas()

    def classify_points(self, points, alpha):
        """按原生四类枚举分类三维查询点。"""
        return self._native.classify_points(_alpha_points(points, 3), float(alpha))

    def classify_simplices(self, vertices, alpha):
        """按原生四类枚举分类原始有限顶点、边、面或四面体。"""
        return self._native.classify_simplices(_alpha_simplex_indices(vertices, 4), float(alpha))

    def get_filtration(self):
        """返回 (单纯形, alpha)；精确阈值相同的事件先返回低维单纯形。

        单纯形第一列为维数，后面是对应数量的原始顶点号，未使用列补 -1。
        输出 alpha 为 float64 预览，不改变内部精确事件顺序。
        """
        return self._native.get_filtration()

    def get_status_intervals(self, vertices):
        """返回边或面的三条临界值及 (Gabriel, 在凸包上) 标志。

        低阈值只有 Gabriel 单纯形需要；凸包上的单纯形没有有限上阈值。
        未使用的阈值为 NaN。临界值输出 float64，分类内部仍使用精确值。
        """
        return self._native.get_status_intervals(_alpha_simplex_indices(vertices, 3))
