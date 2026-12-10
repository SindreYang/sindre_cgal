"""点云形状检测：回传原始行号标签和拟合平面。"""
from operator import index

import numpy as np

from sindre_cgal import _shape_detection


def detect_pointset_planes(points, normals, *, max_distance, neighbors=12, max_angle=20.0, min_region_size=10):
    """以 CGAL 近邻区域增长找平面，返回 (labels, planes)。

    输入为至少三个不重复的 (N,3) 点及对应非零法线。不改写输入。
    labels 为 (N,) int32 原顺序标签，-1 表示未分配；其他值是 planes
    的行号。planes 为 (M,4) 系数 a,b,c,d，满足 ax+by+cz+d=0，
    法向系数已归一化，但正负方向不保证。空结果返回 (0,4)。
    max_distance 以坐标单位表示，max_angle 以度表示，允许 [0,90]。
    min_region_size 和 neighbors 至少为 3，近邻数在小点集上自动收缩。
    """
    integer_values = []
    for v in (neighbors, min_region_size):
        if isinstance(v, (bool, np.bool_)):
            raise TypeError("Region counts must be integers, not booleans")
        i = index(v)
        if not 3 <= i <= np.iinfo(np.int32).max:
            raise ValueError("Region counts must be integers in [3, int32 max]")
        integer_values.append(i)

    p = np.asarray(points, dtype=np.float64, order="C")
    n = np.asarray(normals, dtype=np.float64, order="C")
    return _shape_detection.detect_planes(
        p, n, integer_values[0], float(max_distance), float(max_angle), integer_values[1]
    )
