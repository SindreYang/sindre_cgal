"""点云形状检测：回传原始行号标签和拟合平面。"""
from math import isfinite
from operator import index

import numpy as np

from sindre_cgal import _shape_detection
from sindre_cgal._mesh_query import _query_mesh_arrays


def detect_pointset_planes(
    points, normals, *, max_distance, neighbors=12, max_angle=20.0, min_region_size=10, sort_seeds=True,
    neighbor_radius=None,
):
    """以 CGAL 近邻区域增长找平面，返回 (labels, planes)。

    输入为至少三个不重复的 (N,3) 点及对应非零法线。不改写输入。
    labels 为 (N,) int32 原顺序标签，-1 表示未分配；其他值是 planes
    的行号。planes 为 (M,4) 系数 a,b,c,d，满足 ax+by+cz+d=0，
    法向系数已归一化，但正负方向不保证。空结果返回 (0,4)。
    max_distance 以坐标单位表示，max_angle 以度表示，允许 [0,90]。
    min_region_size 和 neighbors 至少为 3，近邻数在小点集上自动收缩。
    sort_seeds 默认沿用拟合质量排序；False 按输入行顺序选择种子，
    不改变近邻、平面拟合或输出标签的原始行索引。
    neighbor_radius 以坐标单位指定原生球形邻域；为 None 时使用 K 近邻。
    指定半径时不使用 neighbors，但仍要求它满足原有输入约束。
    """
    if not isinstance(sort_seeds, (bool, np.bool_)):
        raise TypeError("sort_seeds must be a boolean")
    integer_values = []
    for v in (neighbors, min_region_size):
        if isinstance(v, (bool, np.bool_)):
            raise TypeError("Region counts must be integers, not booleans")
        i = index(v)
        if not 3 <= i <= np.iinfo(np.int32).max:
            raise ValueError("Region counts must be integers in [3, int32 max]")
        integer_values.append(i)

    radius = 0.0
    if neighbor_radius is not None:
        if isinstance(neighbor_radius, (bool, np.bool_, str, bytes)):
            raise TypeError("neighbor_radius must be a real number")
        radius = float(neighbor_radius)
        if not (radius > 0 and 0 < radius * radius and isfinite(radius * radius)):
            raise ValueError("neighbor_radius must have a finite positive squared value")

    p = np.asarray(points, dtype=np.float64, order="C")
    n = np.asarray(normals, dtype=np.float64, order="C")
    return _shape_detection.detect_planes(
        p, n, integer_values[0], float(max_distance), float(max_angle), integer_values[1], bool(sort_seeds), radius
    )


def detect_mesh_planes(mesh, *, max_distance, max_angle=25.0, min_region_size=1):
    """按三角面的共边邻域拟合平面，返回 (labels, planes)。

    mesh 是 (vertices, faces)，开放曲面可用。labels 保留输入面顺序，
    未分配为 -1；planes 为 (M, 4) 单位法向及常数，符号方向不保证。
    max_distance 使用输入长度单位，max_angle 为 [0, 90] 度，
    min_region_size 为面数。不会修复退化面或不能插入的网格拓扑。
    空面或没有足够的面时返回空平面数组。不保证网格无自相交。
    坐标绝对值须不超过 1e50，且三角面法向必须可用 float64 表示。
    """
    if isinstance(min_region_size, (bool, np.bool_)):
        raise TypeError("Minimum region size must be an integer, not a boolean")
    min_size = index(min_region_size)
    if not 1 <= min_size <= np.iinfo(np.int32).max:
        raise ValueError("Minimum region size must be in [1, int32 max]")
    vertices, faces = _query_mesh_arrays(mesh)
    return _shape_detection.detect_mesh_planes(
        vertices, faces, float(max_distance), float(max_angle), min_size
    )
