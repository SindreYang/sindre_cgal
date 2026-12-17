"""可复用的 CGAL 三角面空间查询。"""
import operator
from numbers import Real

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


def _face_corners(pairs):
    array = np.asarray(pairs)
    if array.ndim != 2 or array.shape[1] != 2 or array.dtype.kind not in "iu":
        raise ValueError("Expected integer (original face index, triangle corner) rows")
    if array.size and (int(array.min()) < 0 or int(array.max()) > np.iinfo(np.int32).max):
        raise ValueError("Face indices and corners must be nonnegative int32")
    return np.asarray(array, dtype=np.int32, order="C")


class TriangleAABBTree:
    """复制三角形数据并建立 AABB 树，可重复查询，允许开口网格。

    不接受退化三角形；面号按原始输入顺序返回。坐标使用输入单位。
    """

    def __init__(self, vertices, faces, *, accelerate_distances=True, distance_samples=None):
        """默认构建距离辅助树；可关闭，或以选定面角作为自定义采样。

        distance_samples 是非空整数 (N,2) 数组，每行依次为原面号和
        该面中的局部角号 0、1、2。两项只改变距离搜索的初始化，不改变
        交点查询或最近距离合同；相等时的面号仍可能不同。
        """
        if not isinstance(accelerate_distances, (bool, np.bool_)):
            raise TypeError("accelerate_distances must be a boolean")
        mesh = _validate(vertices, faces)
        if accelerate_distances and distance_samples is None:
            self._tree = _aabb.TriangleAABBTree(*mesh)
            return
        samples = (np.empty((0, 2), dtype=np.int32) if distance_samples is None
                   else _face_corners(distance_samples))
        if distance_samples is not None and not len(samples):
            raise ValueError("distance_samples must not be empty")
        self._tree = _aabb.TriangleAABBTree(*mesh, bool(accelerate_distances), samples)

    def get_closest_points(self, points, *, hints=None):
        """返回最近点 (N,3)、面号 (N,) 和平方距离 (N,)；等距时不保证选中哪一面。

        hints 可传每个查询一个 (原面号, 局部角号) 两整数，跳过距离辅助
        KD 树并以该原始顶点作为初始候选。不能传任意三维坐标。
        """
        queries = _query_points(points)
        if hints is None:
            return self._tree.closest(queries)
        return self._tree.closest_with_face_corners(queries, _face_corners(hints))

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


def _query_point(point):
    """把单点查询转换为只有一行的坐标矩阵。"""
    point = np.asarray(point)
    if point.shape != (3,):
        raise ValueError("Expected a three-coordinate point")
    return _query_points(point[None, :])


def _epsilon(value):
    """容差使用实数标量，不能将开关误用为非零容差。"""
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise TypeError("epsilon must be a real number")
    return float(value)


class PointKDTree:
    """索引三维离散样本，支持多次查询，重复坐标保留各自的原点号。"""

    def __init__(self, points):
        self._index = _point_search.PointKDTree(_query_points(points))

    def get_neighbors(self, points, k, *, farthest=False, epsilon=0.0):
        """批量返回邻居索引和平方距离；默认精确查询，并列时按原点号排序。

        epsilon 是有限非负的相对误差。正值启用 CGAL 近似 k 最近或最远搜索，
        相对因子 1+epsilon 作用于距离而非平方距离。近似模式只在返回的
        候选内按距离、原点号排序，不保证选中全部临界等距点里的最小行号。
        """
        k = operator.index(k)
        if not 0 <= k <= np.iinfo(np.int32).max:
            raise ValueError("k must be a non-negative 32-bit count")
        return self._index.neighbors(_query_points(points), k, farthest, _epsilon(epsilon))

    def iter_neighbors(self, point, *, farthest=False):
        """按需逐项返回单个查询点的 (原点号, 平方距离)，无需预设 k。

        默认从近到远，farthest=True 时从远到近；等距点按 CGAL 遍历次序。
        每次调用返回独立的单次迭代器，可随时停止，迭代期间保留原索引。
        """
        return self._index.browse(_query_point(point), farthest)

    def get_points_in_radius(self, center, radius, *, epsilon=0.0):
        """返回闭球内的原点索引，按原输入顺序排列。

        epsilon 是坐标单位的有限非负容差。半径 r-epsilon 内含边界必选，
        r+epsilon 外必不选，过渡带可选；容差大于半径时没有必选内球。
        """
        return self._index.radius(_query_point(center), float(radius), _epsilon(epsilon)).reshape(-1)

    def get_points_in_box(self, lower, upper, *, epsilon=0.0):
        """返回闭合轴对齐盒内的原点索引，按原输入顺序排列。

        epsilon 是坐标单位的有限非负容差。各面内缩 epsilon 后仍在盒内
        （含边界）的点必选，外扩 epsilon 后仍在盒外的点必不选，过渡带可选。
        """
        return self._index.box(_query_points([lower, upper]), _epsilon(epsilon)).reshape(-1)

    def get_any_point_in_radius(self, center, radius, *, epsilon=0.0):
        """闭球内找到任一点即返回原点号；未命中返回 None，不保证最近。

        容差同 get_points_in_radius；若仅有过渡带候选，允许返回 None。
        """
        return self._index.any_radius(_query_point(center), float(radius), _epsilon(epsilon))

    def get_any_point_in_box(self, lower, upper, *, epsilon=0.0):
        """闭盒内找到任一点即返回原点号；未命中返回 None，不保证最小点号。

        容差同 get_points_in_box；若仅有过渡带候选，允许返回 None。
        """
        return self._index.any_box(_query_points([lower, upper]), _epsilon(epsilon))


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
