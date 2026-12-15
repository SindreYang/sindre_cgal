"""可复用的 CGAL 三角面空间查询。"""
import operator

import numpy as np

from sindre_cgal import _aabb  # type: ignore
from sindre_cgal import _mesh_query_native  # type: ignore
from sindre_cgal import _point_search  # type: ignore
from sindre_cgal._mesh_query import _query_mesh_arrays
from sindre_cgal.repair import _validate


def _query_points(points):
    """转换坐标并拒绝错误形状和非有限输入。"""
    v = np.asarray(points, dtype=np.float64, order="C")
    if v.ndim != 2 or v.shape[1] != 3 or not np.isfinite(v).all():
        raise ValueError("query points must be finite and have shape (N, 3)")
    return v


class TriangleAABBTree:
    """复制三角形数据并建立 AABB 树，可重复查询，允许开口网格。

    不接受退化三角形；面号按原始输入顺序返回。坐标使用输入单位。
    """

    def __init__(self, vertices, faces):
        self._tree = _aabb.TriangleAABBTree(*_validate(vertices, faces))

    def get_closest_points(self, points):
        """返回最近点 (N,3)、面号 (N,) 和平方距离 (N,)；等距时不保证选中哪一面。"""
        return self._tree.closest(_query_points(points))

    def get_segment_intersections(self, start, end, *, return_geometry=False):
        """返回每条有限线段命中的原始面，按面号升序排列。

        默认仅返回面号；return_geometry=True 时每项为 (面号, 坐标)。
        坐标形状为 (1, 3) 的交点或 (2, 3) 的重合线段，重合端点按离
        start 由近到远排列。包含端点接触，不合并不同面的命中，不推断实体内外。
        """
        if not isinstance(return_geometry, (bool, np.bool_)):
            raise TypeError("return_geometry must be bool")
        query = self._tree.segment_intersection_geometry if return_geometry else self._tree.intersected_faces
        return query(_query_points(start), _query_points(end))

    def get_all_ray_intersections(self, origins, through):
        """返回每条正向无限射线命中的原始面号和坐标。

        origins 与 through 为有限 (N, 3) 数组；through 是射线经过
        的第二点，不是终点。每条射线的结果按原始面号升序排列，不按
        距离排序，不合并不同三角面的命中。未命中返回空列表。
        坐标为 (1, 3) 的交点或 (2, 3) 的共面重合线段，端点按离起点
        由近到远排列。起点接触算命中，两点不得重合。
        """
        return self._tree.all_ray_intersections(_query_points(origins), _query_points(through))

    def get_first_ray_intersections(self, origins, through, *, skip_face_indices=None):
        """按输入顺序返回正向无限射线的最近交点。

        origins 与 through 均为有限 (N, 3) 数组。through 是射线经过
        的第二个点，不是方向向量或裁剪终点；两点不得重合。

        未命中返回 None；命中返回 (原面号, 坐标)。孤立交点的坐标为
        (1, 3)，共面重合线段为 (2, 3)，端点按离起点由近到远排列。
        起点接触算命中；并列最近面不保证选择哪一面。

        skip_face_indices 为整批查询共享的零基原始面号；None 或空序列
        不排除任何面。重复面号等价于仅出现一次，越界面号会报错。
        """
        skipped = []
        if skip_face_indices is not None:
            if isinstance(skip_face_indices, (str, bytes)):
                raise TypeError("skip_face_indices must be an iterable of integer face indices")
            if isinstance(skip_face_indices, np.ndarray) and skip_face_indices.ndim != 1:
                raise ValueError("skip_face_indices must be one-dimensional")
            for value in skip_face_indices:
                if isinstance(value, (bool, np.bool_)):
                    raise TypeError("skip_face_indices must contain integer face indices, not bool")
                idx = operator.index(value)
                if not 0 <= idx <= np.iinfo(np.int32).max:
                    raise ValueError("skip_face_indices contains an out-of-range face index")
                skipped.append(idx)
        return self._tree.first_ray_intersections(_query_points(origins), _query_points(through), skipped)

    def get_any_ray_intersections(self, origins, through, *, return_geometry=False):
        """每条射线返回任意命中的原始面号，未命中返回 None。

        结果按 CGAL 的遍历选择，不承诺最近命中或固定面号。
        return_geometry=True 时，命中返回 (面号, 交点或重合线段端点)。
        """
        if not isinstance(return_geometry, (bool, np.bool_)):
            raise TypeError("return_geometry must be bool")
        query = self._tree.any_ray_intersections if return_geometry else self._tree.any_ray_intersected_faces
        return query(_query_points(origins), _query_points(through))


class PointKDTree:
    """索引三维离散样本，支持多次查询，重复坐标保留各自的原点号。"""

    def __init__(self, points):
        self._index = _point_search.PointKDTree(_query_points(points))

    def get_neighbors(self, points, k, *, farthest=False):
        """批量返回邻居索引和平方距离；并列时按原点号排序。"""
        k = operator.index(k)
        if not 0 <= k <= np.iinfo(np.int32).max:
            raise ValueError("k must be a non-negative 32-bit count")
        return self._index.neighbors(_query_points(points), k, farthest)

    def get_points_in_radius(self, center, radius):
        """返回闭球内的原点索引，按原输入顺序排列。"""
        center = np.asarray(center)
        if center.shape != (3,):
            raise ValueError("Expected a three-coordinate center")
        return self._index.radius(_query_points(center[None, :]), float(radius)).reshape(-1)

    def get_points_in_box(self, lower, upper):
        """返回闭合轴对齐盒内的原点索引，按原输入顺序排列。"""
        return self._index.box(_query_points([lower, upper])).reshape(-1)


class ClosedMeshClassifier:
    """可复用的封闭三角网格点分类器；按壳层奇偶规则判定。"""

    def __init__(self, vertices, faces):
        self._classifier = _mesh_query_native.ClosedMeshClassifier(*_query_mesh_arrays((vertices, faces)))

    def classify(self, points):
        """按输入点顺序返回标签：1 内部、0 边界、-1 外部。"""
        return self._classifier.classify(_query_points(points)).reshape(-1)


def get_mesh_hausdorff_distance(mesh_a, mesh_b, *, error_bound, symmetric=True):
    """在指定绝对误差界内估计三角面之间的 Hausdorff 距离。

    对称模式取两个方向较大值。单向模式只算从 mesh_a 到 mesh_b；
    计算针对整张表面，不是顶点采样距离。可使用有边界的网格。
    """
    return _mesh_query_native.hausdorff(
        *_query_mesh_arrays(mesh_a), *_query_mesh_arrays(mesh_b), float(error_bound), symmetric,
    )


def is_mesh_hausdorff_distance_larger(mesh_a, mesh_b, *, distance_bound, error_bound, symmetric=True):
    """使用 CGAL 原生判定两张三角表面的有界误差距离是否超过阈值。

    distance_bound 与 error_bound 使用网格坐标单位，均须为有限正数，
    且平方须为有限正数。默认取两个方向较大值；symmetric=False 只判定
    mesh_a 到 mesh_b。两张网格均可有边界。接近阈值时结果受误差界和
    浮点运算影响，不能当作精确的等值或公差认证。
    """
    return _mesh_query_native.hausdorff_larger(
        *_query_mesh_arrays(mesh_a), *_query_mesh_arrays(mesh_b),
        float(distance_bound), float(error_bound), symmetric,
    )


class SegmentAABBTree2:
    """索引二维线段，重复线段保留原有编号。端点为两个 (N, 2) 数组。"""

    def __init__(self, start, end):
        self._tree = _aabb.SegmentAABBTree2(
            np.asarray(start, dtype=np.float64, order="C"),
            np.asarray(end, dtype=np.float64, order="C"),
        )

    def get_segment_intersections(self, start, end):
        """逐条返回命中的原始零基编号，升序排列。端点接触和共线重叠均算命中。"""
        return self._tree.intersected_segments(
            np.asarray(start, dtype=np.float64, order="C"),
            np.asarray(end, dtype=np.float64, order="C"),
        )
