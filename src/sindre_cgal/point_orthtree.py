"""CGAL 正交树的点分区、三角面分区与空间查询。"""

from operator import index

import numpy as np

_INT32_MAX = np.iinfo(np.int32).max


def _integer(value, name, lower=1, upper=_INT32_MAX):
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be an integer, not bool")
    number = index(value)
    if not lower <= number <= upper:
        raise ValueError(f"{name} must be in [{lower},{upper}]")
    return number


def _rows(values, dims, *, single=False):
    result = np.asarray(values, dtype=np.float64, order="C")
    if single and result.ndim == 1:
        result = result.reshape(1, -1)
    if result.ndim != 2 or result.shape[1] not in dims or (single and result.shape[0] != 1):
        raise ValueError(f"Expected coordinates with dimension in {dims}")
    if not np.isfinite(result).all():
        raise ValueError("Coordinates must be finite")
    return result


def _point_result(raw, dimension):
    bounds, parent, children, leaves = raw
    return bounds.reshape(len(bounds), 2, dimension), parent, children, leaves


def partition_points(points, *, max_depth=10, max_points=20):
    """按格子容量分区，返回 (bounds, parent, children, point_leaf)。

    points 为 (N,D) 有限坐标，D 为 2 到 6；D=2/3 原四叉/八叉树合同不变。
    bounds 为 (M,2,D) float64 格子最小角/最大角，而非节点内容的包围盒。
    parent 为 (M,) 父索引，根为 -1；children 为 (M,2**D) 子索引，叶全为 -1。
    子序号的第 d 位区分第 d 轴的低侧和高侧；分割面上的点进入高侧。
    point_leaf 为 (N,) 原始输入行的叶节点。所有索引均为 int32。

    深度在 0 到 30；达到深度上限或剩余坐标完全重合时，允许超过叶容量。
    高维每次分割产生 2**D 个子格（包括空格），节点上限为 262144。
    空集不构造根格。按 float64 的精确值计算，极近格边界转换为浮点后
    可能重合，以 point_leaf 为实际分配依据。不修改输入。
    """
    from sindre_cgal import _point_orthtree

    points = _rows(points, (2, 3, 4, 5, 6))
    depth = _integer(max_depth, "max_depth", 0, 30)
    bucket = _integer(max_points, "max_points")
    return _point_result(_point_orthtree.build(points, depth, bucket), points.shape[1])


class PointOrthtree:
    """保存二维或三维点集的树，以便重复定位、邻居和叶格查询。

    参数和分格结果与 partition_points 的 2D/3D 合同相同。
    graded=True 仅用于 3D，通过 CGAL grade() 添加节点，使共面的相邻叶
    深度至多相差一；分级后节点上限 262144。构造时持有输入的私有副本。
    """

    def __init__(self, points, *, max_depth=10, max_points=20, graded=False):
        from sindre_cgal import _point_orthtree

        points = _rows(points, (2, 3))
        self._dimension = points.shape[1]
        if not isinstance(graded, (bool, np.bool_)):
            raise TypeError("graded must be bool")
        depth = _integer(max_depth, "max_depth", 0, 30)
        bucket = _integer(max_points, "max_points")
        tree_type = _point_orthtree.PointTree2 if self._dimension == 2 else _point_orthtree.PointTree3
        self._tree = tree_type(points, depth, bucket, bool(graded))

    def get_partition(self):
        """返回新建的 (bounds, parent, children, point_leaf) 数组。"""
        return _point_result(self._tree.get_partition(), self._dimension)

    def locate(self, points):
        """定位 (M,D) 查询点所在叶，根格外或空树返回 -1。"""
        return self._tree.locate(_rows(points, (self._dimension,)))

    def get_knn(self, point, k):
        """返回 (原点行号, 平方距离)；距离递增，并列项不保证取舍或顺序。"""
        return self._tree.get_knn(_rows(point, (self._dimension,), single=True), _integer(k, "k"))

    def get_in_radius(self, point, radius):
        """返回开球内全部邻居，严格小于 radius（相切不计），同 get_knn 格式。"""
        return self._tree.get_in_radius(_rows(point, (self._dimension,), single=True), float(radius))

    def get_knn_in_radius(self, point, k, radius):
        """返回开球内至多 k 个最近点，同 get_knn 格式。"""
        return self._tree.get_knn_in_radius(
            _rows(point, (self._dimension,), single=True), _integer(k, "k"), float(radius)
        )

    def get_intersected_leaves(self, point, radius):
        """返回与闭球相交的叶编号（含相切及空叶），按编号升序。"""
        return self._tree.get_intersected_leaves(
            _rows(point, (self._dimension,), single=True), float(radius)
        )


def partition_mesh_faces(vertices, faces, *, max_depth=8, max_faces=20, min_extent=0.0):
    """分区三角网格，返回 (bounds, parent, children, offsets, face_indices)。

    vertices 为 (N,3)；faces 为 (F,3) 零基原始顶点号，要求一致朝向的
    三角曲面网格，可开口。返回格几何同三维 partition_points。每个叶的
    原面号为 face_indices[offsets[i]:offsets[i+1]]，按编号升序；
    非叶不返回面。三角面跨格或接触格边界时可被多个叶引用，不是唯一分配。

    max_depth 为 0 到 30；max_faces 为分割前的目标容量。min_extent 是
    拆分后每个轴允许的最小格边长，可传一个值或三个值（非负）。
    节点/面引用预算超出时报错，不返回部分网格。
    """
    from sindre_cgal import _point_orthtree

    vertices = _rows(vertices, (3,))
    faces = np.asarray(faces)
    if faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu":
        raise ValueError("Expected (F,3) integer face indices")
    if faces.size and (faces.min() < 0 or faces.max() >= len(vertices) or faces.max() > _INT32_MAX):
        raise ValueError("Face index out of range")
    depth = _integer(max_depth, "max_depth", 0, 30)
    bucket = _integer(max_faces, "max_faces")
    extents = np.asarray(min_extent, dtype=np.float64)
    if extents.ndim == 0:
        extents = np.full(3, extents)
    if extents.shape != (3,) or not np.isfinite(extents).all() or (extents < 0.0).any():
        raise ValueError("min_extent must be a non-negative scalar or three axis extents")
    bounds, parent, children, offsets, ids = _point_orthtree.partition_faces(
        vertices, np.ascontiguousarray(faces, dtype=np.int32), depth, bucket, extents.reshape(1, 3)
    )
    return bounds.reshape(len(bounds), 2, 3), parent, children, offsets, ids
